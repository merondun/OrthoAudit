"""Parse and normalize annotations without guessing ambiguous parentage."""
import gzip
import math
import re
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from urllib.parse import quote, unquote

from .common import AuditError, op

GENES = {
    'gene', 'pseudogene', 'ncRNA_gene', 'protein_coding_gene'
}

TX = {
    'mRNA', 'transcript', 'RNA', 'lncRNA', 'lnc_RNA',
    'ncRNA', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'miRNA',
    'pre_miRNA', 'pseudogenic_transcript', 'primary_transcript',
    'antisense_RNA', 'scRNA', 'SRP_RNA', 'RNase_P_RNA',
    'RNase_MRP_RNA', 'scaRNA', 'pseudogenic_rRNA',
    'pseudogenic_tRNA', 'C_gene_segment', 'V_gene_segment',
    'telomerase_RNA', 'vault_RNA', 'Y_RNA', 'guide_RNA',
    'ribozyme', 'D_gene_segment', 'J_gene_segment', 'precursor_RNA'
}

STRUCTURAL = {
    'region', 'chromosome', 'supercontig', 'contig',
    'biological_region', 'mobile_genetic_element',
    'sequence_feature', 'origin_of_replication',
    'repeat_region', 'regulatory_region', 'binding_site',
    'recombination_feature', 'assembly_gap', 'gap',
    'D_loop', 'centromere', 'telomere',
    'match', 'cDNA_match', 'EST_match', 'protein_match',
    'nucleotide_match', 'match_part', 'sequence_alteration_artifact'
}
# documented non-genic functional features; these need not have a gene parent
NONGENIC = {
    'CAGE_cluster', 'conserved_region', 'nucleotide_cleavage_site',
    'nucleotide_motif', 'repeat_instability_region', 'replication_start_site',
    'sequence_alteration', 'sequence_comparison', 'TSS',
    'transcription_start_site', 'chromosome_breakpoint',
    'meiotic_recombination_region', 'mitotic_recombination_region',
    'non_allelic_homologous_recombination_region', 'sequence_secondary_structure',
    'protein_binding_site', 'CAAT_signal', 'DNaseI_hypersensitive_site',
    'DNAseI_hypersensitive_site', 'enhancer', 'enhancer_blocking_element',
    'GC_rich_promoter_region', 'imprinting_control_region', 'insulator',
    'locus_control_region', 'matrix_attachment_site',
    'epigenetically_modified_region', 'promoter', 'response_element',
    'replication_regulatory_region', 'silencer', 'TATA_box',
    'transcriptional_cis_regulatory_region', 'minisatellite', 'microsatellite',
    'direct_repeat', 'dispersed_repeat', 'inverted_repeat', 'tandem_repeat',
    'stem_loop',
}
SYMBOL_KEYS = ('gene_symbol', 'gene', 'symbol', 'gene_name')
# identifiers and placeholders that are never gene symbols, including Ensembl stable IDs (ENSGALG00010011577)
NOISE = re.compile(r'^(?:LOC[_-]?\d+|(?:CROPOR|GALGAL|CROCMA|CLSSLG)[_-]?\d+|ENS[A-Z]{0,8}[GTP]\d{11}|'
                   r'egapxtmp|MSTRG[._]|(?:XP|XM|NP|NM|YP|WP|XR|NR)_\d+|gene-|gnl\|)', re.I)
MULTI_ATTRS = {'Parent', 'Derives_from', 'Alias', 'Dbxref', 'Ontology_term'}
# descriptive GTF qualifiers that may legitimately repeat on one record (INSDC/RefSeq evidence and
# cross-references, GENCODE/Ensembl tags); values are merged. Every other key, including all
# identifiers and symbols used to build the gene graph, must stay unique.
GTF_REPEATABLE = {'tag', 'db_xref', 'inference', 'gene_synonym', 'transl_except', 'note',
                  'experiment', 'function', 'EC_number', 'old_locus_tag', 'ont',
                  'go_component', 'go_function', 'go_process'}


def valid_symbol(value, extra_pattern=''):
    return bool(value and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value)
                and not value.isdigit() and value.casefold() not in
                {'na', 'none', 'null', 'unknown', 'uncharacterized', 'hypothetical'}
                and not NOISE.match(value)
                and not re.search(r'_(?:CROPOR|GALGAL)_\d+(?:[.-].*)?$', value, re.I)
                and not (extra_pattern and re.search(extra_pattern, value)))


def usable(gene, pattern=''):
    """Symbol and candidates under the current placeholder rules, which can be stricter than the scan's."""
    names = [s for s in gene['symbol_candidates'] if valid_symbol(s, pattern)]
    return (names[0] if len(names) == 1 else ''), names


def identifier_like(symbols, minimum=20):
    """Accepted symbols that share one text frame around a long number, e.g. LINC01234 -> LINC#."""
    frames = defaultdict(list)
    for name in symbols:
        if re.search(r'\d{5,}', name):
            frames[re.sub(r'\d+', '#', name)].append(name)
    return {frame: {'count': len(names), 'examples': sorted(names)[:3]}
            for frame, names in sorted(frames.items()) if len(names) >= minimum}


def enc(value):
    return quote(str(value), safe='._:-')


def decode(value):
    if re.search(r'%(?![0-9A-Fa-f]{2})', value):
        raise AuditError(f'invalid percent escape in GFF3 attribute: {value[:80]}')
    return unquote(value)


def attrs(text):
    # list attributes are decoded element by element, preserving encoded commas
    if text == '.':
        return {}, 'gff'
    result = {}
    if re.match(r'\s*[^\s=;]+=', text):
        for item in text.strip().split(';'):
            if not item.strip():
                continue
            if '=' not in item:
                raise AuditError(f'invalid GFF3 attribute: {item[:80]}')
            key, value = item.strip().split('=', 1)
            # keys may start with a digit, as in PASA/TransDecoder 5_prime_partial and 3_prime_partial
            if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.:-]*', key):
                raise AuditError(f'invalid GFF3 attribute key: {key}')
            if key in result:
                raise AuditError(f'duplicate GFF3 attribute key: {key}')
            result[key] = [decode(v) for v in value.split(',')] if key in MULTI_ATTRS else decode(value)
        return result, 'gff'
    pattern = re.compile(r'\s*([^\s;]+)\s+"((?:[^"\\]|\\.)*)"\s*(?:;|$)')
    pos = 0
    while pos < len(text):
        if not text[pos:].strip():
            break
        match = pattern.match(text, pos)
        if not match:
            raise AuditError(f'invalid GTF attributes near {text[pos:pos+80]!r}')
        key, value = match.groups()
        value = re.sub(r'\\([\\"])', r'\1', value)
        if key in result:
            if key not in GTF_REPEATABLE:
                raise AuditError(f'duplicate GTF attribute: {key} (only descriptive evidence '
                                 'attributes may repeat; identifiers and symbols must be unique)')
            result[key] += ',' + value
        else:
            result[key] = value
        pos = match.end()
    return result, 'gtf'


def attr_text(values):
    return ';'.join(f'{k}=' + (','.join(enc(x) for x in v) if isinstance(v, list) else enc(v))
                    for k, v in values.items()) or '.'


@dataclass(slots=True)
class Feature:
    seqid: str
    source: str
    kind: str
    start: int
    end: int
    score: str
    strand: str
    phase: str
    attrs: dict
    line: int = 0

    @property
    def key(self):
        return self.attrs['ID']

    @property
    def parents(self):
        return tuple(self.attrs.get('Parent', []))

    def fields(self):
        return [self.seqid, self.source, self.kind, str(self.start), str(self.end),
                self.score, self.strand, self.phase]


@dataclass
class Annotation:
    rows: list
    index: dict
    genes: dict
    transcripts: dict
    owners: dict
    ancestors: dict
    depth: dict
    notices: Counter = field(default_factory=Counter)


def genome_lengths(path):
    lengths, name = {}, None
    with op(path) as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                names = line[1:].split()
                if not names or names[0] in lengths:
                    raise AuditError(f'{path}:{number}: empty or duplicate FASTA identifier')
                name = names[0]
                lengths[name] = 0
            else:
                if name is None or not re.fullmatch('[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+', line):
                    raise AuditError(f'{path}:{number}: invalid nucleotide FASTA sequence')
                lengths[name] += len(line)
    if not lengths or any(n == 0 for n in lengths.values()):
        raise AuditError(f'{path}: empty FASTA or empty sequence')
    return lengths


def load(path, lengths=None):
    rows, index, notices = [], {}, Counter()
    inferred_genes, inferred_txs = defaultdict(list), defaultdict(list)
    with op(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith('##FASTA'):
                notices['embedded_fasta_ignored_using_paired_genome'] += 1
                break
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\r\n').split('\t')
            try:
                if len(f) != 9:
                    raise AuditError('expected exactly nine tab-separated columns')
                start, end = int(f[3]), int(f[4])
                if start < 1 or end < start or f[6] not in {'+', '-', '.', '?'} or f[7] not in {'.', '0', '1', '2'}:
                    raise AuditError('invalid coordinates, strand or phase')
                if lengths is not None and f[0] not in lengths:
                    raise AuditError(f'seqid {f[0]!r} absent from FASTA; seqids are never automatically renamed')
                a, fmt = attrs(f[8])
                if f[5] != '.':
                    # keep every original score, including non-numeric tool-specific values
                    a.setdefault('original_score', f[5])
                    f[5] = '.'
                if fmt == 'gtf':
                    gid, tid = a.get('gene_id'), a.get('transcript_id')
                                        # distinguish additional Liftoff gene copies
                    if f[1].lower() == 'liftoff' and gid:
                        copy = a.get('extra_copy_number', '0')

                        if not copy.isdigit():
                            raise AuditError(
                                f'invalid Liftoff extra_copy_number: {copy}'
                            )

                        if int(copy) > 0:
                            a['original_gene_id'] = gid
                            gid = f'{gid}__liftoff_copy_{int(copy)}'
                            a['gene_id'] = gid
                            notices['liftoff_copy_features_renamed'] += 1
                    if not gid and f[2] not in STRUCTURAL | NONGENIC:
                        raise AuditError('GTF feature lacks gene_id')
                    if f[2] in GENES:
                        a['ID'] = gid
                    elif f[2] in TX:
                        if not tid:
                            raise AuditError('GTF transcript lacks transcript_id')
                        a.update(ID=tid, Parent=[gid])
                    elif gid:
                        if not tid:
                            raise AuditError('GTF child feature lacks transcript_id')
                        if 'ID' in a:
                            a.setdefault('previous_feature_id', a.pop('ID'))
                        a['Parent'] = [tid]
                    if gid:
                        inferred_genes[gid].append(len(rows))
                    if tid and f[2] not in GENES:
                        inferred_txs[tid].append((gid, len(rows)))
                if not a.get('ID'):
                    a['ID'] = f'annotaudit_row_{number}'
                    a['annotaudit_inferred_id'] = 'true'
                    notices['row_ids_generated'] += 1
                if not str(a['ID']).strip() or any(c in a['ID'] for c in '\t\r\n\x00'):
                    raise AuditError('empty or control-containing feature ID')
                row = Feature(f[0], f[1], f[2], start, end, f[5], f[6], f[7], a, number)
                if row.kind in GENES | TX and 'annotaudit_inferred_id' in a:
                    raise AuditError(f'{row.kind} lacks an explicit ID')
                if row.key in index:
                    old = index[row.key]
                    if (row.kind in GENES | TX or 'annotaudit_inferred_id' in old.attrs or 'annotaudit_inferred_id' in row.attrs
                            or (old.kind, old.seqid, old.strand, old.parents) != (row.kind, row.seqid, row.strand, row.parents)):
                        raise AuditError(f'duplicate or inconsistent feature ID {row.key!r}')
                else:
                    index[row.key] = row
                rows.append(row)
            except (ValueError, TypeError) as exc:
                raise AuditError(f'{path}:{number}: {exc}') from None

    # preserve standalone circular D-loop records; coding overhangs still need reconciliation
    if lengths is not None:
        circular = {r.seqid for r in rows if r.kind == 'region'
                    and str(r.attrs.get('Is_circular', '')).lower() == 'true'
                    and r.start == 1 and r.end == lengths[r.seqid]}
        for r in rows:
            size = lengths[r.seqid]
            if r.end <= size:
                continue
            if (r.kind == 'D_loop' and r.seqid in circular and not r.parents
                    and r.start <= size and r.end - r.start + 1 <= size):
                notices['circular_D_loop_preserved'] += 1
                continue
            raise AuditError(f'{path}:{r.line}: {r.kind} coordinates {r.start}..{r.end} exceed '
                             f'{r.seqid} length {size}; unsupported circular feature or invalid coordinates')

    def synth(key, kind, children, parents=(), extra=None):
        if key in index:
            raise AuditError(f'{path}: synthetic ID collides with existing ID: {key}')
        if len({r.seqid for r in children}) != 1 or len({r.strand for r in children} - {'.', '?'}) > 1:
            raise AuditError(f'{path}: inconsistent seqids/strands for inferred {kind} {key}')
        a = {'ID': key, 'annotaudit_inferred_feature': kind}
        if parents:
            a['Parent'] = list(parents)
        if extra:
            a.update(extra)
        strands = {r.strand for r in children} - {'.', '?'}
        row = Feature(children[0].seqid, 'annotaudit', kind, min(r.start for r in children),
                      max(r.end for r in children), '.', next(iter(strands), '.'), '.', a)
        index[key] = row
        rows.append(row)
        notices['inferred_' + kind] += 1
        return row

    # split conflicting inferred Liftoff gene models by chromosome and strand
    split_gene_meta = {}

    for gid, offsets in list(inferred_genes.items()):

        children = [rows[i] for i in offsets]
        seqids = {r.seqid for r in children}
        strands = {r.strand for r in children} - {'.', '?'}

        # leave consistent gene models unchanged
        if len(seqids) == 1 and len(strands) <= 1:
            continue

        # restrict automatic splitting to inferred Liftoff genes
        if gid in index or not all(
                r.source.lower() == 'liftoff' for r in children):
            continue

        if any(r.strand not in {'+', '-'} for r in children):
            raise AuditError(
                f'{path}: ambiguous strand in conflicting Liftoff gene {gid}'
            )

        loci = defaultdict(list)

        for i in offsets:
            row = rows[i]
            loci[(row.seqid, row.strand)].append(i)

        del inferred_genes[gid]

        notices['liftoff_gene_ids_split_across_loci'] += 1
        notices['liftoff_split_loci_generated'] += len(loci)

        for n, ((seqid, strand), indices) in enumerate(
                sorted(loci.items()), 1):

            new_gid = f'{gid}__liftoff_locus_{n}'

            if new_gid in index or new_gid in inferred_genes:
                raise AuditError(
                    f'{path}: split gene ID collision: {new_gid}'
                )

            inferred_genes[new_gid] = indices

            split_gene_meta[new_gid] = {
                'original_gene_id': rows[indices[0]].attrs.get(
                    'original_gene_id', gid),
                'annotaudit_liftoff_locus_split': 'true'
            }

            for i in indices:
                row = rows[i]

                row.attrs.setdefault('original_gene_id', gid)
                row.attrs['gene_id'] = new_gid
                row.attrs['annotaudit_liftoff_locus_split'] = 'true'

                if row.kind in TX:
                    row.attrs['Parent'] = [new_gid]

    # construct inferred gene models
    for gid, offsets in inferred_genes.items():
        if gid not in index:
            synth(
                gid, 'gene', [rows[i] for i in offsets],
                extra=split_gene_meta.get(gid)
            )
        elif index[gid].kind not in GENES:
            raise AuditError(
                f'{path}: gene ID {gid} collides with a non-gene feature'
            )
    for tid, items in inferred_txs.items():
        gids = {rows[i].attrs['gene_id'] for _, i in items}
        if len(gids) != 1:
            raise AuditError(f'{path}: transcript {tid} has multiple gene_id values')
        if tid not in index:
            synth(tid, 'transcript', [rows[i] for _, i in items], gids)
        elif index[tid].kind not in TX:
            raise AuditError(f'{path}: transcript ID {tid} collides with a non-transcript feature')

    # orphan RNAs and missing explicit gene rows have unambiguous inferred wrappers
    absent = defaultdict(list)
    for row in list(rows):
        if row.kind in TX:
            if not row.parents:
                gid = row.attrs.get('gene_id') or row.key + '.gene'
                row.attrs['Parent'] = [gid]
            if len(row.parents) != 1:
                raise AuditError(f'{path}: transcript {row.key} must have one gene parent')
            if row.parents[0] not in index:
                absent[row.parents[0]].append(row)
    for gid, children in absent.items():
        synth(gid, 'gene', children)

    # direct gene children are wrapped, preserving the original feature types
    direct = defaultdict(list)
    for row in rows:
        if row.kind not in GENES | TX | STRUCTURAL | NONGENIC:
            for parent in row.parents:
                if parent in index and index[parent].kind in GENES:
                    direct[parent].append(row)
        # normalize adjacent UTRs attached directly to pseudogenes
    pseudo_children = defaultdict(list)

    for row in rows:
        for parent in row.parents:
            if parent in index and index[parent].kind == 'pseudogene':
                pseudo_children[parent].append(row)

    for gid, children in pseudo_children.items():
        gene = index[gid]

        outside = [
            r for r in children
            if r.start < gene.start or r.end > gene.end
        ]

        if not outside:
            continue

        if all(
            r.kind in {'five_prime_UTR', 'three_prime_UTR'}
            and r.seqid == gene.seqid
            and r.strand == gene.strand
            and r.strand in {'+', '-'}
            and (r.end == gene.start - 1 or r.start == gene.end + 1)
            for r in outside
        ):
            gene.attrs.setdefault(
                'orthoaudit_original_gene_start', str(gene.start)
            )
            gene.attrs.setdefault(
                'orthoaudit_original_gene_end', str(gene.end)
            )

            gene.start = min([gene.start] + [r.start for r in outside])
            gene.end = max([gene.end] + [r.end for r in outside])

            notices['pseudogene_span_extended_for_adjacent_UTRs'] += 1
    for gid, children in direct.items():
        tid = gid + '.annotaudit_tx'
        synth(tid, 'transcript', children, [gid])
        for row in children:
            row.attrs['Parent'] = [tid if p == gid else p for p in row.parents]

    # validate the graph iteratively; input row order is irrelevant
    children, indegree = defaultdict(list), {}
    for key, row in index.items():
        indegree[key] = len(row.parents)
        for parent in row.parents:
            if parent not in index:
                raise AuditError(f'{path}: missing Parent {parent!r} for {key!r}; cannot infer safely')
            children[parent].append(key)
        if len(set(row.parents)) != len(row.parents):
            raise AuditError(f'{path}: duplicate Parent link on {key}')
    queue = deque(k for k, n in indegree.items() if n == 0)
    owners, ancestors, depth, order = {}, {}, {}, []
    while queue:
        key = queue.popleft()
        row = index[key]
        roots = {g for p in row.parents for g in owners[p]}
        owners[key] = {key} if row.kind in GENES else roots
        ancestors[key] = {key} if row.kind in TX else {t for p in row.parents for t in ancestors[p]}
        depth[key] = 1 + max((depth[p] for p in row.parents), default=-1)
        order.append(key)
        for child in children[key]:
            indegree[child] -= 1
            if indegree[child] == 0:
                queue.append(child)
    if len(order) != len(index):
        raise AuditError(f'{path}: cyclic Parent links')
    genes = {k: r for k, r in index.items() if r.kind in GENES}
    txs = {k: r for k, r in index.items() if r.kind in TX}
    if not genes:
        raise AuditError(f'{path}: no gene models')
    for row in rows:
        if len(owners[row.key]) > 1:
            raise AuditError(f'{path}: {row.key} is shared across genes; reconcile before scan')
        # preserve non-genic features without guessing gene ownership
        if not owners[row.key]:
            requires_gene = (
                row.kind in GENES | TX
                or row.kind in {
                    'CDS', 'exon', 'intron',
                    'five_prime_UTR', 'three_prime_UTR',
                    'UTR', 'start_codon', 'stop_codon',
                    'pseudogenic_exon', 'coding_exon',
                    'noncoding_exon', 'non_coding_exon'
                }
            )

            if requires_gene:
                raise AuditError(
                    f'{path}:{row.line}: {row.key} ({row.kind}, '
                    f'source={row.source}, parents={row.parents}) '
                    f'has no gene ancestor'
                )

            if row.kind not in STRUCTURAL:
                notices[f'nongenic_feature_preserved:{row.kind}'] += 1
        if row.kind in TX:
            if len(owners[row.key]) != 1:
                raise AuditError(f'{path}: transcript {row.key} lacks unique gene ancestry')
            if len(row.parents) != 1:
                raise AuditError(f'{path}: transcript {row.key} has ambiguous parentage')
            parent = index[row.parents[0]]
            if parent.kind not in GENES:
                notices[f'nested_transcript:{parent.kind}->{row.kind}'] += 1
        if row.kind in GENES and any(index[p].kind not in STRUCTURAL for p in row.parents):
            raise AuditError(f'{path}: gene {row.key} is nested under a non-structural feature')
        for parent in row.parents:
            p = index[parent]

            # sequence identifiers must always agree
            if row.seqid != p.seqid:
                raise AuditError(
                    f'{path}:{row.line}: seqid disagreement with Parent {parent}'
                )

            # preserve explicit gene-transcript relationships despite strand conflicts
            if (row.strand in {'+', '-'} and
                    p.strand in {'+', '-'} and
                    row.strand != p.strand):

                if row.kind in TX and p.kind in GENES:
                    notices['gene_transcript_strand_disagreement'] += 1
                    row.attrs['annotaudit_strand_conflict'] = 'true'

                else:
                    raise AuditError(
                        f'{path}:{row.line}: strand disagreement '
                        f'between {row.key} ({row.kind}, {row.strand}) '
                        f'and {parent} ({p.kind}, {p.strand})'
                    )

            # child coordinates must remain within parent boundaries
            if row.start < p.start or row.end > p.end:
                raise AuditError(
                    f'{path}:{row.line}: feature outside Parent {parent}'
                )
        if row.kind == 'CDS':
            if not ancestors[row.key]:
                raise AuditError(f'{path}: CDS lacks transcript ancestry: {row.key}')
            for tid in ancestors[row.key]:
                if index[tid].parents[0] not in genes:
                    raise AuditError(f'{path}: nested coding transcript {tid} requires reconciliation')
        if row.kind == 'CDS' and row.phase == '.':
            raise AuditError(f'{path}:{row.line}: CDS phase is missing; supply 0/1/2 explicitly')
        if row.kind == 'CDS' and row.strand not in {'+', '-'}:
            raise AuditError(f'{path}:{row.line}: CDS strand must be + or -')
        if row.kind == 'CDS' and (str(row.attrs.get('transl_table', '1')) != '1' or row.attrs.get('transl_except')):
            notices['CDS_with_nonstandard_translation_or_exception'] += 1
    owners = {k: next(iter(v), '') for k, v in owners.items()}
    model = Annotation(rows, index, genes, txs, owners, ancestors, depth, notices)
    validate_cds(model, path)
    return model


def validate_cds(model, path):
    blocks = defaultdict(list)
    for row in model.rows:
        if row.kind == 'CDS':
            for tid in model.ancestors[row.key]:
                blocks[tid].append(row)
    for tid, parts in blocks.items():
        ordered = sorted(parts, key=lambda r: r.start, reverse=model.index[tid].strand == '-')
        by_coord = sorted(parts, key=lambda r: r.start)
        if any(b.start <= a.end for a, b in zip(by_coord, by_coord[1:])):
            model.notices['transcripts_with_overlapping_CDS'] += 1
        for left, right in zip(ordered, ordered[1:]):
            expected = (3 - ((left.end - left.start + 1 - int(left.phase)) % 3)) % 3
            if int(right.phase) != expected:
                model.notices['transcripts_with_phase_discontinuity'] += 1
                break


def inventory(model, extra_pattern=''):
    desc = defaultdict(list)
    for row in model.rows:
        if model.owners[row.key]:
            desc[model.owners[row.key]].append(row)
    result = {}
    for gid, gene in model.genes.items():
        candidates, biotypes, accessions = {}, [], set()
        children = desc[gid]
        rows = [gene] + [r for r in children if r is not gene]
        # an annotation written by `orthoaudit assign` states each symbol in gene_symbol; its gene_name and
        # Name are display labels that fall back to the new gene ID, so they are not read as symbols
        keys = ('gene_symbol',) if any('symbol_status' in r.attrs for r in rows) else SYMBOL_KEYS
        for row in rows:
            for key in keys + (('Name',) if row is gene and keys is SYMBOL_KEYS else ()):
                value = row.attrs.get(key, '')
                # NCBI GTF uses the symbol as gene_id and repeats it in `gene`, so an explicit symbol
                # attribute counts even when it equals the ID; a display Name equal to the ID does not
                if (value != gid or key != 'Name') and valid_symbol(value, extra_pattern):
                    candidates.setdefault(value.casefold(), value)
                    break
            for key in ('gene_biotype', 'gene_type', 'biotype', 'original_biotype'):
                if row.attrs.get(key):
                    biotypes.append(row.attrs[key])
            for key in ('ID', 'Name', 'protein_id', 'transcript_id', 'Dbxref', 'db_xref'):
                value = row.attrs.get(key, '')
                value = ','.join(value) if isinstance(value, list) else value
                accessions.update(re.findall(r'(?<![A-Za-z0-9])(?:[NXWY][MPR]_\d+(?:\.\d+)?)(?!\d)', value))
        has_cds = any(r.kind == 'CDS' for r in children)
        is_lnc = any(re.sub('[^a-z0-9]', '', v.casefold()) in
                     {'lncrna', 'lincrna', 'longnoncodingrna', 'longintergenicnoncodingrna'} for v in biotypes)
        is_lnc |= any(r.kind in {'lncRNA', 'lnc_RNA'} for r in children)
        # distinguish gene-level from transcript-level biotypes
        gene_biotypes = [
            gene.attrs[k] for k in
            ('gene_biotype', 'gene_type', 'biotype', 'original_biotype')
            if gene.attrs.get(k)
        ]

        lnc_types = {
            'lncrna', 'lincrna', 'longnoncodingrna',
            'longintergenicnoncodingrna'
        }

        gene_is_lnc = any(
            re.sub('[^a-z0-9]', '', v.casefold()) in lnc_types
            for v in gene_biotypes
        )

        # reject explicit gene-level conflicts
        if gene_is_lnc and has_cds:
            raise AuditError(
                f'{gid}: gene-level lncRNA biotype conflicts with CDS features'
            )

        # permit coding genes with noncoding transcript isoforms
        if has_cds and is_lnc:
            model.notices['CDS_genes_with_lncRNA_annotations'] += 1
            is_lnc = False

            if not gene_biotypes:
                biotypes = [
                    v for v in biotypes
                    if re.sub('[^a-z0-9]', '', v.casefold()) not in lnc_types
                ]
        biotype = biotypes[0] if biotypes else ('pseudogene' if gene.kind == 'pseudogene' else
                   'protein_coding' if has_cds else 'lncRNA' if is_lnc else 'unknown')
        vals = sorted(candidates.values(), key=str.casefold)
        result[gid] = {'seqid': gene.seqid, 'start': gene.start, 'end': gene.end, 'strand': gene.strand,
                       'symbol': vals[0] if len(vals) == 1 else '', 'symbol_candidates': vals,
                       'biotype': biotype, 'has_cds': has_cds, 'is_lnc': is_lnc,
                       'accessions': sorted(accessions)}
    return result


def write_normalized(model, path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'wt') as handle:
        handle.write('##gff-version 3\n')
        for row in sorted(model.rows, key=lambda r: (model.depth[r.key], r.seqid, r.start, r.end, r.key)):
            handle.write('\t'.join(row.fields() + [attr_text(row.attrs)]) + '\n')


def translation_gff(model, path):
    # tool-facing identifiers avoid GFF/FASTA/OrthoFinder delimiter ambiguities
    coding = defaultdict(list)
    exons = defaultdict(list)

    for row in model.rows:
        if row.kind == 'CDS':
            for tid in model.ancestors[row.key]:
                coding[tid].append(row)

        elif row.kind == 'exon':
            for tid in model.ancestors[row.key]:
                exons[tid].append(row)
    excluded = []
    for tid, parts in coding.items():
        related = [model.index[tid], model.genes[model.owners[tid]]] + parts
        tables = {str(r.attrs.get('transl_table', '1')) for r in related}
        # gffread's default translation must not silently stand in for another code
        if tables - {'1'} or any(r.attrs.get('transl_except') for r in related):
            excluded.append(tid)
    for tid in excluded:
        del coding[tid]
    mapping = {f't{i:08d}': model.owners[tid] for i, tid in enumerate(sorted(coding), 1)}
    with open(path, 'w') as handle:
        handle.write('##gff-version 3\n')
        for i, tid in enumerate(sorted(coding), 1):
            safe = f't{i:08d}'
            tx = model.transcripts[tid]
            a = {'ID': safe}
            fields = tx.fields()
            fields[2] = 'mRNA'
            handle.write('\t'.join(fields + [attr_text(a)]) + '\n')
            for row in sorted(exons[tid], key=lambda r: r.start):
                a = {'Parent': [safe]}
                handle.write('\t'.join(row.fields() + [attr_text(a)]) + '\n')
            for row in sorted(coding[tid], key=lambda r: r.start):
                a = {'Parent': [safe]}
                handle.write('\t'.join(row.fields() + [attr_text(a)]) + '\n')
    return mapping
