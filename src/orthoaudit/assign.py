"""Name and renumber one scan sample using only phylogenetic ortholog evidence."""
import csv
import hashlib
import json
import random
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from . import annotation as annotation_module
from .annotation import GENES, TX, attr_text, enc, load, usable
from .common import AuditError, digest, json_read, json_write, lock, say, signature, stage, table, valid_stage
from .orthology import load_compact
from .phylogeny import ranks

SUFFIXES = ('.gff3', '.gtf', '.symbols.tsv', '.id_map.tsv', '.reference_order.tsv', '.assignment.json',
            '.summary.tsv', '.repeated_symbols.tsv', '.summary.png', '.summary.pdf')
# plain-language groups of symbol_status values, in the order they are reported
OUTCOMES = (('native', 'Existing name kept'),
            ('native_review', 'Existing name kept; orthologs suggest another'),
            ('preferred', 'Named from the preferred reference'),
            ('nearest', 'Named from the nearest named ortholog'),
            ('tied', 'Candidates disagree; left unnamed'),
            ('unnamed', 'No name available'))


def outcome(status):
    if status.startswith('preferred_reference'):
        return 'preferred'
    if status.startswith('nearest_ortholog'):
        return 'nearest'
    return {'native': 'native', 'native_conflict_review': 'native_review', 'native_ortholog_tie_review': 'native_review',
            'ortholog_tie_unresolved': 'tied', 'native_conflict_unresolved': 'tied'}.get(status, 'unnamed')



def natural(value):
    return tuple((1, int(x)) if x.isdigit() else (0, x.casefold()) for x in re.split(r'(\d+)', value))


def decide(gid, gene, hits, seed, preferred='', override_native=False, tie_policy='unresolved'):
    # hits are (rank, symbol, reference, reference_gene_id, accessions)
    native = gene['symbol']
    native_candidates = gene['symbol_candidates']
    tags = {'symbol_status': 'unresolved', 'symbol_rank': '', 'symbol_reference': '',
            'symbol_reference_gene_id': '', 'symbol_random_seed': '', 'symbol_candidates': [],
            'original_symbol': native, 'native_candidates': native_candidates}
    chosen = ''
    if native and (not override_native or not hits):
        chosen = native
        conflict = any(h[1].casefold() != native.casefold() for h in hits)
        tags.update(symbol_status='native_conflict_review' if conflict else 'native', symbol_rank=0)
    elif native_candidates and not override_native:
        # do not silently replace conflicting input names
        tags['symbol_status'] = 'native_conflict_unresolved'
    elif hits:
        favoured = [h for h in hits if h[2] == preferred] if preferred else []
        nearest = min(h[0] for h in hits)
        pool = favoured or [h for h in hits if h[0] == nearest]
        options = {h[1].casefold() for h in pool}
        status = 'preferred_reference' if favoured else 'nearest_ortholog'
        tags['symbol_candidates'] = sorted(options)
        tags['symbol_multiple_orthologs'] = len({(h[2], h[3]) for h in pool}) > 1
        # a reference votes once per candidate, not once per paralogue
        support = {s: len({h[2] for h in pool if h[1].casefold() == s}) for s in options}
        tags['symbol_primary_support'] = support
        if len(options) > 1:
            maximum = max(support.values())
            options = {s for s in options if support[s] == maximum}
            if len(options) == 1:
                status += '_tie_support'
        # additional tiers can break ties, never introduce a new candidate
        if len(options) > 1:
            for rank in sorted({h[0] for h in hits if h not in pool}):
                counts = {s: len({h[2] for h in hits if h[0] == rank and h not in pool
                                  and h[1].casefold() == s}) for s in options}
                maximum = max(counts.values())
                options = {s for s in options if counts[s] == maximum}
                if len(options) == 1:
                    status += '_tie_tree_support'
                    break
        tags['symbol_remaining_candidates'] = sorted(options)
        if len(options) > 1 and tie_policy == 'seeded':
            rng = random.Random(int.from_bytes(hashlib.sha256(f'{seed}\0{gid}'.encode()).digest(), 'big'))
            options = {rng.choice(sorted(options))}
            status += '_tie_seeded'
            tags['symbol_random_seed'] = seed
        if len(options) == 1:
            selected = next(iter(options))
            match = min((h for h in pool if h[1].casefold() == selected),
                        key=lambda h: (h[0], h[2], h[3], h[1]))
            chosen = match[1]
            tags.update(symbol_status=status + '_provisional', symbol_rank=match[0],
                        symbol_reference=match[2], symbol_reference_gene_id=match[3],
                        symbol_reference_accessions=match[4])
        elif native:
            # even explicit override does not erase a native name on an unresolved tie
            chosen = native
            tags.update(symbol_status='native_ortholog_tie_review', symbol_rank=0)
        else:
            tags['symbol_status'] = 'ortholog_tie_unresolved'
    elif native_candidates:
        tags['symbol_status'] = 'native_conflict_unresolved'
    tags['symbol_alternatives'] = sorted({h[1] for h in hits if h[1].casefold() != chosen.casefold()} |
                                        {s for s in native_candidates if s.casefold() != chosen.casefold()}, key=lambda s: (s.casefold(), s))
    tags['symbol_evidence'] = [{'rank': h[0], 'symbol': h[1], 'reference': h[2], 'gene_id': h[3], 'accessions': h[4]} for h in sorted(hits)]
    tags['symbol_support_datasets'] = len({h[2] for h in hits if h[1].casefold() == chosen.casefold()})
    tags['symbol_native_changed'] = bool(native and chosen.casefold() != native.casefold())
    return chosen, tags


def renumber(model, prefix):
    order = sorted(model.genes, key=lambda g: (natural(model.genes[g].seqid), model.genes[g].start, model.genes[g].end, g))
    mapping = {g: f'{prefix}{i:06d}' for i, g in enumerate(order, 1)}
    children = defaultdict(list)
    for key in model.index:
        if model.owners[key] and key not in model.genes:
            children[model.owners[key]].append(key)
    for gid in order:
        counts = Counter()
        for key in sorted(children[gid], key=lambda k: (model.index[k].kind not in TX, model.index[k].start,
                                                        model.index[k].end, model.index[k].kind, k)):
            kind = 't' if model.index[key].kind in TX else 'f'
            counts[kind] += 1
            mapping[key] = f'{mapping[gid]}.{kind}{counts[kind]:0{3 if kind == "t" else 5}d}'
    if set(mapping.values()) & (set(model.index)-set(mapping)):
        raise AuditError('new IDs collide with retained structural feature IDs')
    return order, mapping


def labels_for(order, mapping, decisions, genes):
    labels, duplicate = {}, defaultdict(list)
    for gid in order:
        symbol = decisions[gid][0]
        labels[gid] = symbol or (f'lncRNA_{mapping[gid]}' if genes[gid]['is_lnc'] else mapping[gid])
        if symbol:
            duplicate[symbol.casefold()].append(gid)
    used = {v.casefold() for v in labels.values()}
    for group in duplicate.values():
        if len(group) > 1:
            # reserve the bare name for the sole matching native locus, if any
            native = [g for g in group if genes[g]['symbol'] and
                      genes[g]['symbol'].casefold() == decisions[g][0].casefold()]
            anchor = native[0] if len(native) == 1 else None
            n = 0
            for gid in group:
                if gid == anchor:
                    continue
                while True:
                    n += 1
                    name = f'{decisions[gid][0]}-L{n}'
                    if name.casefold() not in used:
                        break
                labels[gid] = name
                used.add(name.casefold())
    if len({v.casefold() for v in labels.values()}) != len(labels):
        raise AuditError('gene_name collision between symbols and generated IDs; change --id-prefix')
    return labels


def scalar(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')) if isinstance(value, (list, dict, bool)) else str(value)


def write_outputs(temp, name, model, genes, order, mapping, decisions, labels, reference_ranks, args):
    def gtf_escape(value):
        return str(value).replace('\\', '\\\\').replace('"', '\\"').replace('\t', ' ').replace('\r', ' ').replace('\n', ' ')
    exons, exon_genes = set(), set()
    positions = {g: i for i, g in enumerate(order)}
    with open(temp / (name + '.gff3'), 'w') as gff, open(temp / (name + '.gtf'), 'w') as gtf:
        gff.write('##gff-version 3\n# orthoaudit: phylogeny-guided provisional gene symbols\n')
        gtf.write('# generated by orthoaudit; GTF attributes, one transcript per child row\n')
        for row in sorted(model.rows, key=lambda r: (positions.get(model.owners[r.key], -1), model.depth[r.key], r.start, r.end, r.key)):
            gid = model.owners[row.key]
            if not gid:
                gff.write('\t'.join(row.fields() + [attr_text(row.attrs)]) + '\n')
                continue
            symbol, tags = decisions[gid]
            attrs = dict(row.attrs)
            for key in list(attrs):
                if key.startswith(('symbol_', 'eggnog_')) or key in {'gene', 'symbol', 'gene_symbol', 'gene_name', 'gene_id', 'transcript_id', 'gene_type', 'gene_biotype', 'display_label'}:
                    del attrs[key]
            attrs['ID'] = mapping[row.key]
            if row.parents:
                attrs['Parent'] = [mapping.get(p, p) for p in row.parents]
            attrs['previous_id'] = row.key
            if 'Derives_from' in attrs:
                if any(p not in model.index for p in attrs['Derives_from']):
                    raise AuditError(f'{row.key}: unknown Derives_from reference')
                attrs['Derives_from'] = [mapping.get(p, p) for p in attrs['Derives_from']]
            if 'protein_id' in attrs and attrs['protein_id'] in mapping:
                attrs['previous_protein_id'] = attrs['protein_id']
                attrs['protein_id'] = mapping[attrs['protein_id']]
            if 'Name' in attrs:
                attrs.setdefault('previous_name', attrs['Name'])
            if row.key in model.genes or row.key in model.transcripts or 'Name' in attrs:
                attrs['Name'] = labels[gid] if row.key in model.genes else mapping[row.key]
            attrs['gene_name'] = labels[gid]
            attrs['gene_biotype'] = genes[gid]['biotype']
            for key in ('geneID', 'locus_tag'):
                if key in attrs or row.key in model.genes:
                    if key in attrs:
                        attrs.setdefault('previous_' + key, attrs[key])
                    attrs[key] = mapping[gid]
            if symbol:
                attrs['gene_symbol'] = symbol
                attrs['gene'] = symbol
            if row.key in model.genes:
                attrs.update(previous_gene_id=gid, display_label=labels[gid])
            if row.key in model.genes or row.key in model.transcripts:
                attrs.update({k: scalar(v) for k, v in tags.items() if v != ''})
            gff.write('\t'.join(row.fields() + [attr_text(attrs)]) + '\n')
            tids = [''] if row.key in model.genes else sorted(model.ancestors[row.key])
            for tid in tids:
                a = {k: ','.join(v) if isinstance(v, list) else v for k, v in attrs.items()}
                a['gene_id'] = mapping[gid]
                a['gene_type'] = genes[gid]['biotype']
                if tid:
                    a['transcript_id'] = mapping[tid]
                    if row.key not in model.transcripts:
                        a['Parent'] = mapping[tid]
                fields = row.fields()
                if row.key in model.genes:
                    fields[2] = 'gene'
                elif row.key in model.transcripts:
                    fields[2] = 'transcript'
                if fields[2] == 'exon':
                    exons.add(tid)
                    exon_genes.add(gid)
                text = ' '.join(f'{k} "{gtf_escape(v)}";' for k, v in a.items())
                gtf.write('\t'.join(fields + [text]) + '\n')
    missing_exons = sorted(set(model.transcripts)-exons)
    genes_without_exons = sorted(set(model.genes)-exon_genes)
    if (missing_exons or genes_without_exons) and args.require_exons:
        raise AuditError(f'{len(missing_exons)} transcripts and {len(genes_without_exons)} genes lack exons; '
                         f'--require-exons prevents publishing this GTF. Examples: {(missing_exons + genes_without_exons)[:5]}')
    # re-read the emitted GFF to verify graph links and coordinates before publication
    check = load(temp / (name + '.gff3'))
    if len(check.genes) != len(model.genes) or len(check.transcripts) != len(model.transcripts):
        raise AuditError('output hierarchy validation changed gene/transcript counts')
    tagkeys = sorted({k for _, tags in decisions.values() for k in tags})
    table(temp / (name + '.symbols.tsv'), ['old_gene_id', 'gene_id', 'gene_name', 'gene_symbol', 'gene_biotype'] + tagkeys,
          ({'old_gene_id': g, 'gene_id': mapping[g], 'gene_name': labels[g], 'gene_symbol': decisions[g][0],
            'gene_biotype': genes[g]['biotype'], **{k: scalar(v) for k, v in decisions[g][1].items()}} for g in order))
    table(temp / (name + '.id_map.tsv'), ['old_id', 'new_id', 'feature', 'old_gene_id', 'new_gene_id'],
          ({'old_id': k, 'new_id': v, 'feature': model.index[k].kind, 'old_gene_id': model.owners[k],
            'new_gene_id': mapping[model.owners[k]]} for k, v in mapping.items()))
    table(temp / (name + '.reference_order.tsv'), ['dataset', 'rank', 'preferred'],
          ({'dataset': d, 'rank': n, 'preferred': str(d == args.preferred_reference).lower()}
           for d, n in sorted(reference_ranks.items(), key=lambda x: (x[1], x[0]))))
    summary = {'sample': args.sample, 'genes': len(genes), 'transcripts': len(model.transcripts),
               'statuses': dict(Counter(tags['symbol_status'] for _, tags in decisions.values())),
               'transcripts_without_exons': missing_exons, 'seed': args.seed, 'id_prefix': args.id_prefix,
               'genes_without_exons': genes_without_exons,
               'preferred_reference': args.preferred_reference,
               'override_native': args.override_native, 'tie_policy': args.tie_policy,
               'proximity': 'rooted MRCA tiers; reference support within tier, then other tiers for ties; no branch lengths'}
    json_write(temp / (name + '.assignment.json'), summary)
    summarize(temp, name, order, decisions, reference_ranks, args)


def summarize(temp, name, order, decisions, reference_ranks, args):
    """Tables and a figure of where the names came from; a reading aid, not a further decision."""
    total = len(order)
    statuses = Counter(decisions[g][1]['symbol_status'] for g in order)
    transferred = [g for g in order if decisions[g][1]['symbol_status'].endswith('_provisional')]
    moved_genes = set(transferred)
    sources = Counter(decisions[g][1]['symbol_reference'] for g in transferred)
    support = Counter(decisions[g][1]['symbol_support_datasets'] for g in transferred)
    competing = sum(bool(decisions[g][1]['symbol_alternatives']) for g in transferred)
    excluded = sum(bool(decisions[g][1]['symbol_excluded']) for g in order)
    share = lambda n, whole: round(100*n/whole, 2) if whole else ''
    rows = [{'section': 'outcome', 'item': status, 'detail': dict(OUTCOMES)[outcome(status)], 'genes': n, 'percent': share(n, total)}
            for status, n in sorted(statuses.items(), key=lambda kv: ([k for k, _ in OUTCOMES].index(outcome(kv[0])), -kv[1], kv[0]))]
    rows += [{'section': 'transferred_from', 'item': ds, 'genes': sources[ds], 'percent': share(sources[ds], len(transferred)),
              'detail': f'tree rank {rank}' + ('; preferred reference' if ds == args.preferred_reference else '')}
             for ds, rank in sorted(reference_ranks.items(), key=lambda kv: (kv[1], kv[0])) if ds != args.sample]
    rows += [{'section': 'transferred_support', 'item': n, 'detail': 'reference datasets carrying the transferred name',
              'genes': support[n], 'percent': share(support[n], len(transferred))} for n in sorted(support)]
    rows += [{'section': 'transferred_review', 'item': 'other_names_proposed', 'detail': 'transferred names with a competing candidate',
              'genes': competing, 'percent': share(competing, len(transferred))},
             {'section': 'excluded', 'item': 'placeholder_names_ignored', 'detail': 'genes whose existing name is an identifier or excluded pattern',
              'genes': excluded, 'percent': share(excluded, total)}]
    table(temp / (name + '.summary.tsv'), ['section', 'item', 'detail', 'genes', 'percent'], rows)
    # one symbol on several genes: paralogues, split models or many-to-one orthology, all worth a look
    loci = defaultdict(list)
    for g in order:
        if decisions[g][0]:
            loci[decisions[g][0].casefold()].append(g)
    repeated = []
    for group in loci.values():
        if len(group) > 1:
            moved = [g for g in group if g in moved_genes]
            repeated.append({'symbol': decisions[group[0]][0], 'genes': len(group), 'existing': len(group) - len(moved),
                             'transferred': len(moved),
                             'references': ';'.join(sorted({decisions[g][1]['symbol_reference'] for g in moved}))})
    repeated.sort(key=lambda r: (-r['transferred'], -r['genes'], r['symbol'].casefold()))
    table(temp / (name + '.repeated_symbols.tsv'), ['symbol', 'genes', 'existing', 'transferred', 'references'], repeated)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter
    ink, quiet, blue = '#191919', '#666666', '#257de0'
    groups = Counter(outcome(status) for status in statuses.elements())
    panels = [('A  |  How each gene was named', [(label, groups[key]) for key, label in OUTCOMES], total, 'of all genes'),
              ('B  |  Where transferred names came from (nearest reference first)',
               [(f'{ds}  (rank {rank}' + (', preferred)' if ds == args.preferred_reference else ')'), sources[ds])
                for ds, rank in sorted(reference_ranks.items(), key=lambda kv: (kv[1], kv[0])) if ds != args.sample and sources[ds]],
               len(transferred), 'of transferred names'),
              ('C  |  Names given to the most genes',
               [(r['symbol'] + (f"  ({r['existing']} existing)" if r['existing'] else ''), r['genes'])
                for r in sorted(repeated, key=lambda r: (-r['genes'], r['symbol'].casefold()))[:15]], None, '')]
    heights = [max(len(bars), 1.5) for _, bars, _, _ in panels]
    longest = max((len(label) for _, bars, _, _ in panels for label, _ in bars), default=10)
    # fixed bar pitch, panel gaps and margins in inches, whatever the number of bars
    bars_in, gap, top, bottom = .27*sum(heights), .8, .75, .7
    height = bars_in + 2*gap + top + bottom
    fig, axes = plt.subplots(3, 1, figsize=(max(7.5, 4.6 + .075*longest), height),
                             gridspec_kw={'height_ratios': heights, 'hspace': gap/(bars_in/3),
                                          'top': 1 - top/height, 'bottom': bottom/height})
    for ax, (title, bars, whole, unit) in zip(axes, panels):
        ax.set_title(title, loc='left', fontsize=9.5, color=ink, pad=8)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
        ax.spines['bottom'].set_color('#d9d9d9')
        ax.tick_params(axis='x', colors=quiet, labelsize=8, length=0)
        ax.tick_params(axis='y', colors=ink, labelsize=8.5, length=0)
        if not bars:
            ax.set_yticks([])
            ax.set_xticks([])
            ax.text(0, .5, 'None', color=quiet, fontsize=8.5, va='center', transform=ax.transAxes)
            continue
        labels, values = zip(*bars)
        ax.barh(range(len(bars)), values, height=.55, color=blue)
        ax.set_yticks(range(len(bars)), labels)
        ax.set_ylim(len(bars) - .5, -.5)
        ax.set_xlim(0, max(values)*1.22 or 1)
        ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
        for i, value in enumerate(values):
            note = f'{value:,}' + (f'  ({100*value/whole:.1f}% {unit})' if whole else '')
            ax.text(value + max(values)*.012, i, note, va='center', fontsize=8, color=ink)
    axes[-1].set_xlabel('Genes', fontsize=8.5, color=quiet)
    fig.suptitle(f'Symbol assignment: {args.sample}', x=.01, y=1 - .2/height, ha='left', fontsize=11, color=ink)
    fig.text(.01, .12/height, 'Transferred names are provisional. A name on many genes can reflect paralogues, split models or one reference gene '
             'matching several loci.', fontsize=7.5, color=quiet)
    for suffix in ('.summary.png', '.summary.pdf'):
        fig.savefig(temp / (name + suffix), dpi=200, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def publish(stage_dir, prefix, key, overwrite):
    receipt = Path(str(prefix) + '.complete.json')
    targets = [Path(str(prefix) + s) for s in SUFFIXES]
    expected = {p.name: digest(stage_dir / p.name) for p in targets}
    if receipt.is_file():
        old = json_read(receipt)
        if old.get('key') == key and all(p.is_file() and digest(p) == expected[p.name] for p in targets):
            say('skip assign publication: verified complete output set')
            return
    if not overwrite and (receipt.exists() or any(p.exists() for p in targets)):
        raise AuditError('assignment outputs already exist with different settings or changed content; choose a new --out-prefix or --overwrite')
    with tempfile.TemporaryDirectory(prefix='.assign-publish-', dir=prefix.parent) as tmp:
        tmp = Path(tmp)
        backups, written = {}, []
        try:
            for p in targets + [receipt]:
                if p.exists():
                    backup = tmp / p.name
                    p.replace(backup)
                    backups[p] = backup
            for p in targets:
                incoming = tmp / ('new-' + p.name)
                shutil.copyfile(stage_dir / p.name, incoming)
                incoming.replace(p)
                written.append(p)
            json_write(receipt, {'key': key, 'outputs': expected})
        except BaseException:
            for p in written + [receipt]:
                p.unlink(missing_ok=True)
            for dest, backup in backups.items():
                backup.replace(dest)
            raise


def assign(args):
    scan = args.scan.resolve()
    prefix = args.out_prefix.resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    # lock both the scan and the output folder, in a stable order
    from contextlib import ExitStack
    with ExitStack() as stack:
        for folder in sorted({scan, prefix.parent}):
            stack.enter_context(lock(folder))
        manifest = json_read(scan / 'scan.json')
        if manifest.get('schema') != 1 or args.sample not in manifest.get('samples', {}):
            raise AuditError(f'unknown sample {args.sample}; choose one of {sorted(manifest.get("samples", {}))}')
        entries, genes = manifest['samples'], {}
        input_paths = set()
        for ds, entry in entries.items():
            prep = scan / entry['prepared']
            if digest(prep / 'annotation.gff3.gz') != entry['annotation_sha256'] or digest(prep / 'genes.json') != entry['genes_sha256']:
                raise AuditError(f'{ds}: scan annotation cache changed; rerun scan')
            genes[ds] = json_read(prep / 'genes.json')
            input_paths.update(Path(p).resolve() for p in entry['inputs'].values())
        for path in [Path(str(prefix) + s) for s in SUFFIXES + ('.complete.json',)]:
            if path in input_paths or path == scan / 'scan.json' or scan / 'work' in path.parents or scan / 'results' in path.parents:
                raise AuditError(f'assignment would overwrite an input or scan artifact: {path}')
        ortho = scan / manifest['orthology']
        receipt = json_read(ortho / 'complete.json')
        if digest(ortho / 'complete.json') != manifest['orthology_receipt_sha256'] or not valid_stage(ortho, receipt['key']):
            raise AuditError('scan orthology cache changed or is incomplete; rerun scan')
        reference_ranks = ranks(ortho / 'SpeciesTree_rooted.txt', args.sample)
        if set(reference_ranks) != set(entries):
            raise AuditError('scan tree and annotation sample sets disagree')
        if args.preferred_reference and (args.preferred_reference == args.sample or args.preferred_reference not in entries):
            raise AuditError('--preferred-reference must be a non-target sample in the scan')
        model = load(scan / entries[args.sample]['prepared'] / 'annotation.gff3.gz')
        pairs, _ = load_compact(ortho)
        # the scan recorded every candidate name; names that today's rules or --exclude-symbol-regex
        # treat as placeholders are neither kept as existing names nor transferred from a reference
        named = {ds: {gid: usable(g, args.exclude_symbol_regex)[0] for gid, g in records.items()}
                 for ds, records in genes.items() if ds != args.sample}
        target, decisions = {}, {}
        for gid, gene in genes[args.sample].items():
            symbol, candidates = usable(gene, args.exclude_symbol_regex)
            target[gid] = {**gene, 'symbol': symbol, 'symbol_candidates': candidates}
            hits = []
            for ds, other in pairs.get((args.sample, gid), set()):
                if named[ds][other]:
                    hits.append((reference_ranks[ds], named[ds][other], ds, other, genes[ds][other]['accessions']))
            decisions[gid] = decide(gid, target[gid], hits, args.seed, args.preferred_reference,
                                    args.override_native, args.tie_policy)
            decisions[gid][1].update(original_symbol=gene['symbol'],
                                     symbol_excluded=[s for s in gene['symbol_candidates'] if s not in candidates])
        order, mapping = renumber(model, args.id_prefix)
        labels = labels_for(order, mapping, decisions, target)
        deps = {'scan': digest(scan / 'scan.json'), 'sample': args.sample, 'id_prefix': args.id_prefix,
                'seed': args.seed, 'preferred': args.preferred_reference, 'require_exons': args.require_exons,
                'override_native': args.override_native, 'tie_policy': args.tie_policy,
                'exclude_symbol_regex': args.exclude_symbol_regex, 'symbol_rules_sha256': digest(Path(annotation_module.__file__)),
                'assignment_code_sha256': digest(Path(__file__)), 'output_name': prefix.name}
        cache = scan / 'work' / 'assignments' / signature(str(prefix))[:16]
        result = stage(cache, deps, lambda temp: write_outputs(temp, prefix.name, model, target, order,
                              mapping, decisions, labels, reference_ranks, args))
        publish(result, prefix, json_read(result / 'complete.json')['key'], args.overwrite)
        summary = json_read(result / (prefix.name + '.assignment.json'))
        say(f"assigned {summary['genes']:,} genes; {summary['transcripts']:,} transcripts")
        for status, n in sorted(summary['statuses'].items()):
            say(f'  {status}: {n}')
        def rows(suffix):
            with open(result / (prefix.name + suffix), newline='') as handle:
                return list(csv.DictReader(handle, delimiter='\t'))
        report = rows('.summary.tsv')
        donors = [r for r in report if r['section'] == 'transferred_from' and int(r['genes'])]
        if donors:
            say('names transferred from: ' + '; '.join(f"{r['item']} {int(r['genes']):,}" for r in
                                                       sorted(donors, key=lambda r: -int(r['genes']))[:5]))
        ignored = next(int(r['genes']) for r in report if r['section'] == 'excluded')
        if ignored:
            say(f'{ignored:,} existing names were ignored as identifiers or excluded patterns')
        repeats = rows('.repeated_symbols.tsv')
        if repeats:
            say(f"{len(repeats):,} names are on more than one gene; most genes: "
                + ', '.join(f"{r['symbol']} x{r['genes']}" for r in sorted(repeats, key=lambda r: -int(r['genes']))[:5]))
        if summary['transcripts_without_exons'] or summary['genes_without_exons']:
            say(f"warning: {len(summary['transcripts_without_exons'])} transcripts and {len(summary['genes_without_exons'])} genes lack exons; "
                'GTF is unsuitable for exon counting without review')
        say(f'complete: {prefix}.gff3 / .gtf / .symbols.tsv / .id_map.tsv / .reference_order.tsv / .summary.tsv / .summary.png / .repeated_symbols.tsv')
