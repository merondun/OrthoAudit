"""Batch missing-symbol queries by target genome, with exact sequence deduplication."""
import bisect
import gzip
import json
import math
import shutil
from collections import defaultdict

from .annotation import attrs, load
from .common import AuditError, command, digest, json_write, op, say, stage


def merge_intervals(blocks):
    result = []
    for start, end in sorted(blocks):
        if result and start <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


class OverlapIndex:
    def __init__(self, model):
        self.data, self.starts, self.ends = {}, {}, {}
        blocks = defaultdict(list)
        for r in model.rows:
            if r.kind in {'CDS', 'exon'} and model.owners[r.key]:
                blocks[r.seqid, r.strand].append((r.start, r.end, model.owners[r.key], r.kind))
        for key, values in blocks.items():
            values.sort()
            self.data[key] = values
            self.starts[key] = [v[0] for v in values]
            self.ends[key] = []
            high = 0
            for _, end, _, _ in values:
                high = max(high, end)
                self.ends[key].append(high)

    def overlap(self, seqid, strand, blocks):
        intersections = defaultdict(list)
        merged = merge_intervals(blocks)
        denominator = sum(e - s + 1 for s, e in merged)
        key = (seqid, strand)
        for start, end in merged:
            i = bisect.bisect_right(self.starts.get(key, []), end) - 1
            while i >= 0 and self.ends[key][i] >= start:
                a, b, gid, kind = self.data[key][i]
                if b >= start:
                    intersections[gid].append((max(a, start), min(b, end)))
                i -= 1
        result = {}
        for gid, parts in intersections.items():
            result[gid] = sum(e-s+1 for s, e in merge_intervals(parts)) / max(1, denominator)
        return result


def parse_hits(path, lengths, overlap, args):
    hits, pending = {}, defaultdict(list)
    with op(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) != 9:
                raise AuditError(f'{path}:{number}: malformed miniprot GFF')
            a, _ = attrs(f[8])
            start, end = int(f[3]), int(f[4])
            if start < 1 or end < start:
                raise AuditError('invalid miniprot coordinates')
            if f[2] == 'mRNA':
                if not {'ID', 'Target', 'Identity'} <= a.keys():
                    raise AuditError('miniprot mRNA lacks ID/Target/Identity')
                target = a['Target'].split()
                if len(target) < 3 or target[0] not in lengths or a['ID'] in hits:
                    raise AuditError('unknown query or duplicate miniprot alignment ID')
                query, qs, qe = target[0], int(target[1]), int(target[2])
                cov, ident = (qe-qs+1)/lengths[query], float(a['Identity'])
                if qs < 1 or qe < qs or qe > lengths[query] or not math.isfinite(ident) or not 0 <= ident <= 1:
                    raise AuditError('invalid miniprot identity or query coordinates')
                hits[a['ID']] = {'query': query, 'coverage': cov, 'identity': ident, 'seqid': f[0],
                                 'start': start, 'end': end, 'strand': f[6],
                                 'frameshifts': int(a.get('Frameshift', 0)), 'stop_codons': int(a.get('StopCodon', 0))}
            elif f[2] == 'CDS':
                for parent in a.get('Parent', []):
                    pending[parent].append((f[0], f[6], start, end))
    by_query = defaultdict(list)
    for hid, hit in hits.items():
        parts = pending.get(hid, [])
        if not parts or any(c != hit['seqid'] or s != hit['strand'] for c, s, _, _ in parts):
            raise AuditError(f'miniprot alignment {hid} has no CDS or inconsistent CDS coordinates')
        hit['blocks'] = [[s, e] for _, _, s, e in parts]
        fractions = overlap.overlap(hit['seqid'], hit['strand'], hit['blocks'])
        unknown = {}
        for strand in ('.', '?'):
            unknown.update(overlap.overlap(hit['seqid'], strand, hit['blocks']))
        hit['overlap_genes'] = {g: f for g, f in sorted(fractions.items()) if f >= args.min_overlap}
        hit['confident'] = hit['coverage'] >= args.min_cov and hit['identity'] >= args.min_identity
        if not hit['confident']:
            hit['status'] = 'partial_hit'
        elif hit['frameshifts'] or hit['stop_codons']:
            hit['status'] = 'disrupted_hit'
        elif hit['overlap_genes']:
            hit['status'] = 'annotated_unlinked'
        elif fractions or unknown:
            hit['status'] = 'overlap_review'
        else:
            hit['status'] = 'unannotated_hit'
        hit['any_exonic_overlap'] = fractions
        hit['unknown_strand_overlap'] = unknown
        by_query[hit['query']].append(hit)
    if set(pending) - set(hits):
        raise AuditError('miniprot CDS refers to unknown alignment')
    return by_query


def rescue_target(out, target, genome, prep, queries, args, versions):
    # queries are gene records; identical proteins are aligned only once per target
    unique, membership = {}, {}
    for key, sequence in sorted(queries.items()):
        if sequence not in unique:
            unique[sequence] = f'q{len(unique)+1:09d}'
        membership[key] = unique[sequence]
    lengths = {q: len(seq) for seq, q in unique.items()}
    deps = {'genome': digest(genome), 'annotation': digest(prep / 'annotation.gff3.gz'),
            'queries': [[list(k), q] for k, q in membership.items()], 'sequences': unique,
            'miniprot': versions['miniprot'], 'min_cov': args.min_cov, 'min_identity': args.min_identity,
            'min_overlap': args.min_overlap, 'max_intron': args.max_intron, 'max_hits': args.max_hits}

    def build(temp):
        query = temp / 'queries.fa'
        with open(query, 'w') as handle:
            for seq, q in unique.items():
                handle.write(f'>{q}\n{seq}\n')
        say(f'{target}: {len(queries)} donor queries -> {len(unique)} distinct proteins in one miniprot batch')
        gff = temp / 'alignments.gff3'
        log = out / 'logs' / f'miniprot-{target}.log'
        def build_index(index_temp):
            command(['miniprot', '-t', args.threads, '-d', index_temp / 'genome.mpi', genome], log)
        index_folder = stage(out / 'work' / 'miniprot_indexes' / target,
                             {'genome': deps['genome'], 'miniprot': versions['miniprot']}, build_index)
        idx = index_folder / 'genome.mpi'
        command(['miniprot', '-t', args.threads, '--gff', '-G', args.max_intron,
                 '--outn', args.max_hits, '--outs', '0.8', idx, query], log, stdout=gff)
        model = load(prep / 'annotation.gff3.gz')
        hits = parse_hits(gff, lengths, OverlapIndex(model), args)
        with gzip.open(temp / 'evidence.jsonl.gz', 'wt') as handle:
            for key, q in membership.items():
                record = {'source': key[0], 'gene_id': key[1], 'target': target, 'query': q,
                          'hits': hits.get(q, []), 'status': 'hits' if q in hits else 'no_detectable_sequence'}
                handle.write(json.dumps(record, sort_keys=True) + '\n')
        json_write(temp / 'queries.json', {'distinct_sequences': len(unique), 'donor_queries': len(queries),
                                          'thresholds': {k: deps[k] for k in ('min_cov', 'min_identity', 'min_overlap', 'max_intron', 'max_hits')}})
        if args.keep_work:
            dest = out / 'work' / ('miniprot_raw_' + target)
            if dest.exists():
                shutil.rmtree(dest)
            dest.mkdir()
            for p in (gff, query):
                p.replace(dest / p.name)
        else:
            for p in (gff, query):
                p.unlink()
    completed = stage(out / 'work' / ('rescue_' + target), deps, build)
    index_folder = out / 'work' / 'miniprot_indexes' / target
    if not args.keep_work and (index_folder / '.annotaudit-stage.json').is_file():
        shutil.rmtree(index_folder)
    return completed


def load_evidence(folder):
    evidence = {}
    with op(folder / 'evidence.jsonl.gz') as handle:
        for line in handle:
            r = json.loads(line)
            evidence[r['source'], r['gene_id'], r['target']] = r
    return evidence


def best_evidence(records):
    hits = [h | {'source': r['source'], 'source_gene_id': r['gene_id']} for r in records for h in r['hits']]
    if not hits:
        return {'status': 'no_detectable_sequence', 'donors_tested': len(records)}
    priority = {'annotated_unlinked': 0, 'unannotated_hit': 1, 'overlap_review': 2,
                'disrupted_hit': 3, 'partial_hit': 4}
    hits.sort(key=lambda h: (priority[h['status']], -h['coverage']*h['identity'], -h['coverage'],
                              h['source'], h['source_gene_id'], h['seqid'], h['start']))
    best = dict(hits[0])
    best['donors_tested'] = len(records)
    loci = defaultdict(list)
    for hit in hits:
        if hit['confident']:
            loci[hit['seqid'], hit['strand']].append((hit['start'], hit['end']))
    best['confident_loci'] = sum(len(merge_intervals(v)) for v in loci.values())
    best['multiple_loci_review'] = best['confident_loci'] > 1
    return best
