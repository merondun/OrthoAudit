"""Symbol auditing and reference-relative orthogroup coverage reports."""
import json
import csv
import math
import sys
import argparse
import re
import shutil
import subprocess
from contextlib import ExitStack
from pathlib import Path
from collections import Counter, defaultdict

from .annotation import usable
from .common import MARKER_FRACTION, marker_fraction, table, digest, json_write, say
from .rescue import best_evidence

# results layout: the tables and figures most users read sit at the top, supporting tables under extras/
EXTRAS, FIGURES = 'extras', 'figures'
# files a report refresh wrote at the top level before 0.2.1; a refresh into the same directory supersedes them
LEGACY_TOP = ('missing_all_other_species.tsv', 'sample_metadata.tsv', 'symbol_recovery_candidates.tsv', 'symbol_counts.tsv',
              'symbol_counts_biotype.tsv', 'symbol_coverage_cds.tsv', 'repeated_symbol_audit.tsv', 'repeated_symbol_audit_detail.tsv',
              'orthogroup_completeness.tsv', 'orthogroup_completeness_detail.tsv', 'rescuable_orthogroup_hits.tsv',
              'coverage_species_tree.nwk', 'coverage_tree_order.tsv', 'symbol_counts.pdf', 'symbol_counts.png',
              'orthogroup_completeness.pdf', 'orthogroup_completeness.png', 'symbol_counts_all.pdf', 'symbol_counts_all.png')


def located(results, name):
    """A supporting results file: under extras/, or at the top level in scans written before 0.2.1."""
    path = Path(results) / EXTRAS / name
    return path if path.exists() else Path(results) / name


def symbol_index(genes):
    result = {ds: defaultdict(list) for ds in genes}
    spellings = {}
    for ds, records in genes.items():
        for gid, g in records.items():
            if g['symbol']:
                key = g['symbol'].casefold()
                result[ds][key].append(gid)
                spellings.setdefault(key, g['symbol'])
    return result, spellings


def annotation_evidence(symbol, target, symbols, genes, pairs):
    links = defaultdict(set)
    for source in genes:
        if source == target:
            continue
        for gid in symbols[source].get(symbol, []):
            for ds, hit in pairs.get((source, gid), set()):
                if ds == target:
                    links[hit].add(source)
    if not links:
        return None
    names = {genes[target][g]['symbol'].casefold() for g in links if genes[target][g]['symbol']}
    status = 'ortholog_symbol_agree' if symbol in names else 'annotated_different_symbol' if names else 'annotated_without_symbol'
    return {'status': status, 'target_gene_ids': sorted(links),
            'target_symbols': sorted({genes[target][g]['symbol'] for g in links} - {''}),
            'ortholog_donors': sorted(set().union(*links.values())), 'multiple_orthologs': len(links) > 1}


def plan_queries(genes, proteins, pairs, scope):
    symbols, spellings = symbol_index(genes)
    named = sum(bool(symbols[ds]) for ds in genes)
    wanted = defaultdict(dict)
    for key in spellings:
        support = sum(key in symbols[ds] for ds in genes)
        for target in genes:
            if key in symbols[target]:
                continue
            # universal: carried by every other annotation that has symbols at all
            if scope == 'universal' and support != named - bool(symbols[target]):
                continue
            if annotation_evidence(key, target, symbols, genes, pairs):
                continue
            for source in genes:
                for gid in symbols[source].get(key, []):
                    if gid in proteins[source]:
                        wanted[target][source, gid] = proteins[source][gid]
    return wanted


MISSING_COLUMNS = ['sample', 'symbol', 'references_with_symbol', 'status', 'target_gene_ids', 'target_symbols',
                   'source', 'source_gene_id', 'seqid', 'start', 'end', 'strand', 'coverage', 'identity', 'frameshifts',
                   'stop_codons', 'donors_tested', 'confident_loci', 'multiple_loci_review', 'evidence']


# the same symbols without the alignment detail: one flat row per symbol, for any number of carrying annotations
ANY_COLUMNS = ['sample', 'symbol', 'annotations_with_symbol', 'other_named_annotations', 'status', 'target_gene_ids',
               'target_symbols', 'seqid', 'start', 'end', 'strand', 'coverage', 'identity', 'annotations', 'reference_gene_ids']


def write_missing(out, records, genes):
    """Per sample, the symbols it lacks: carried by every other named annotation, and by any other annotation."""
    symbols, _ = symbol_index(genes)
    # an annotation without any symbols cannot show that a symbol is missing elsewhere, so it is not a reference
    named = sum(bool(symbols[d]) for d in genes)
    carriers = defaultdict(list)
    for d in genes:
        for key in symbols[d]:
            carriers[key].append(d)
    missing, found = {d: [] for d in genes}, Counter()
    folder = out / 'missing'
    folder.mkdir(exist_ok=True)
    (out / EXTRAS).mkdir(exist_ok=True)
    with ExitStack() as stack:
        writers = {}
        for ds in genes:
            handle = stack.enter_context(open(folder / (ds + '.any_asm.tsv'), 'w', newline=''))
            writers[ds] = csv.DictWriter(handle, ANY_COLUMNS, delimiter='\t', lineterminator='\n', extrasaction='ignore')
            writers[ds].writeheader()
        for record in records:
            target, key = record['sample'], record['symbol'].casefold()
            if key in symbols[target]:
                continue
            result = {k: v for k, v in record.items() if k not in ('symbol', 'sample')}
            ids = result.get('target_gene_ids', list(result.get('overlap_genes', {})))
            holders, others = carriers[key], named - bool(symbols[target])
            row = {'sample': target, 'symbol': record['symbol'], 'references_with_symbol': len(holders),
                   'status': result['status'], 'target_gene_ids': ';'.join(ids),
                   'target_symbols': ';'.join(genes[target][g]['symbol'] for g in ids),
                   **{k: result.get(k, '') for k in MISSING_COLUMNS[6:-1]}}
            # annotations and reference_gene_ids are parallel ;-separated lists; several genes of one annotation are ,-separated
            writers[target].writerow({**row, 'annotations_with_symbol': len(holders), 'other_named_annotations': others,
                                      'annotations': ';'.join(holders),
                                      'reference_gene_ids': ';'.join(','.join(symbols[d][key]) for d in holders)})
            found[target] += 1
            if len(holders) == others:
                missing[target].append({**row, 'evidence': json.dumps(result, sort_keys=True)})
    current = {ds + suffix for ds in genes for suffix in ('.any_asm.tsv', '.conserved_all_asm.tsv')}
    for ds in genes:
        table(folder / (ds + '.conserved_all_asm.tsv'), MISSING_COLUMNS, missing[ds])
        if ds + '.tsv' not in current:
            (folder / (ds + '.tsv')).unlink(missing_ok=True)     # the pre-0.2.1 name, in a refreshed directory
    table(out / EXTRAS / 'missing_all_other_species.tsv', MISSING_COLUMNS, [r for d in genes for r in missing[d]])
    return missing, found


def write_summary(out, genes, translated, missing, found, orthogroups):
    """One row per sample: gene and symbol counts, missing-symbol counts and the completeness figure's numbers."""
    markers = {r['sample']: r for r in orthogroups}
    rows = []
    for ds in genes:
        names = [g['symbol'].casefold() for g in genes[ds].values() if g['symbol']]
        rows.append({'sample': ds, 'total_genes': len(genes[ds]), 'coding_genes': sum(g['has_cds'] for g in genes[ds].values()),
                     'genes_with_proteins': len(translated[ds]), 'named_genes': len(names), 'unique_symbols': len(set(names)),
                     'extra_symbol_copies': len(names)-len(set(names)), 'unnamed_genes': len(genes[ds])-len(names),
                     'missing_symbols_present_in_all_others': len(missing[ds]), 'missing_symbols_present_in_any_other': found[ds],
                     'marker_orthogroups': markers[ds]['markers'],
                     **{'orthogroups_' + k: markers[ds][k] for k in ('single_copy', 'multiple_copies', 'rescuable', 'unresolved')}})
    table(out / 'summary.tsv', list(rows[0]), rows)


def build_reports(temp, genes, proteins, pairs, groups, evidence, args, metadata=None, species_tree=None):
    datasets = list(genes)
    extras = temp / EXTRAS
    extras.mkdir(exist_ok=True)
    symbols, spellings = symbol_index(genes)
    matrix, detailed = [], []
    for key in sorted(spellings):
        present = sum(key in symbols[d] for d in datasets)
        row = {'symbol': spellings[key], 'present_in': present}
        for target in datasets:
            if key in symbols[target]:
                result = {'status': 'present', 'target_gene_ids': sorted(symbols[target][key])}
            else:
                result = annotation_evidence(key, target, symbols, genes, pairs)
                if result is None:
                    donors = [(d, g) for d in datasets for g in symbols[d].get(key, []) if g in proteins[d]]
                    records = [evidence[d, g, target] for d, g in donors if (d, g, target) in evidence]
                    if records:
                        result = best_evidence(records)
                    elif not donors:
                        result = {'status': 'no_coding_model'}
                    else:
                        result = {'status': 'not_searched' if args.no_rescue else 'outside_rescue_scope'}
            detailed.append({'symbol': spellings[key], 'sample': target, **result})
            ids = result.get('target_gene_ids', list(result.get('overlap_genes', {})))
            detail = ';'.join(ids)
            if result.get('seqid'):
                detail = (f"{result['seqid']}:{result['start']}-{result['end']}({result['strand']}) "
                          f"cov={result['coverage']:.3f} id={result['identity']:.3f}" + (f' overlaps={detail}' if detail else ''))
            row[target] = result['status'] + (':' + detail if detail else '')
        matrix.append(row)
    table(extras / 'symbol_matrix.tsv', ['symbol', 'present_in'] + datasets, matrix)
    missing, found = write_missing(temp, detailed, genes)
    with open(extras / 'symbol_evidence.jsonl', 'w') as handle:
        for row in detailed:
            handle.write(json.dumps(row, sort_keys=True) + '\n')

    # an explicit gene-level lookup is retained for inspection and downstream scripts
    def gene_rows():
        for ds in datasets:
            for gid, gene in genes[ds].items():
                row = {'dataset': ds, 'gene_id': gid, 'symbol': gene['symbol'], 'symbol_candidates': ';'.join(gene['symbol_candidates']),
                       'orthogroup': groups.get((ds, gid), ''), 'protein_length': len(proteins[ds].get(gid, ''))}
                for ref in datasets:
                    links = sorted(g for d, g in pairs.get((ds, gid), set()) if d == ref)
                    if ref == ds:
                        status, matches = 'self', [gid]
                    elif links:
                        names = {genes[ref][g]['symbol'].casefold() for g in links if genes[ref][g]['symbol']}
                        status = 'ortholog_symbol_agree' if gene['symbol'].casefold() in names else 'ortholog_symbol_differs' if names else 'ortholog_no_symbol'
                        matches = links
                    elif gene['symbol'] and gene['symbol'].casefold() in symbols[ref]:
                        status, matches = 'symbol_only', symbols[ref][gene['symbol'].casefold()]
                    else:
                        status, matches = 'no_ortholog', []
                    row[ref + '_status'] = status
                    row[ref + '_match'] = json.dumps([{'gene_id': g, 'symbol': genes[ref][g]['symbol']} for g in matches], separators=(',', ':'))
                yield row
    table(extras / 'gene_matrix.tsv', ['dataset', 'gene_id', 'symbol', 'symbol_candidates', 'orthogroup', 'protein_length'] +
          [d + '_' + k for d in datasets for k in ('status', 'match')], gene_rows())
    translated = {d: set(p) for d, p in proteins.items()}
    orthogroups = write_coverage(genes, temp, metadata, args.figure_height, species_tree, groups=groups, translated=translated,
                                 pairs=pairs, rescue_records=detailed, marker_fraction=args.marker_fraction)
    write_summary(temp, genes, translated, missing, found, orthogroups)


def find_species_tree(folder):
    """Discover a unique rooted tree inside the orthology stage only."""
    folder = Path(folder)
    for name in ('SpeciesTree_rooted.txt', 'SpeciesTree_rooted.nwk',
                 'species_tree.nwk', 'species_tree.newick',
                 'SpeciesTree_rooted_node_labels.txt'):
        hits = sorted({p.resolve() for p in folder.rglob(name) if p.is_file()})
        if len(hits) == 1:
            return hits[0]
        if len(hits) > 1:
            say(f'WARNING: multiple {name} files; specify --species-tree explicitly')
            return None
    return None


def load_species_tree(path, samples, tip_map=None):
    """Require an exact one-to-one mapping of tree tips to audited sample IDs."""
    from Bio import Phylo
    import csv
    from Bio.Phylo.NewickIO import NewickError
    try:
        tree = Phylo.read(str(path), 'newick')
    except NewickError as exc:
        raise ValueError(f'invalid Newick tree: {exc}') from exc
    tips = tree.get_terminals()
    names = [tip.name for tip in tips]
    if None in names or len(set(names)) != len(names):
        raise ValueError('species tree has missing or duplicate tip names')
    mapping = {}
    if tip_map is not None:
        with open(tip_map, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                key, val = row['tree_tip'], row['sample']
                if key in mapping:
                    raise ValueError(f'duplicate tree tip in mapping: {key}')
                mapping[key] = val
        if set(mapping) - set(names):
            raise ValueError('tip map contains names absent from the tree')
    for tip in tips:
        tip.name = mapping.get(tip.name, tip.name)
    observed = [tip.name for tip in tips]
    expected = set(samples)
    if len(set(observed)) != len(observed) or set(observed) != expected:
        raise ValueError(f'tree/sample mismatch; missing={sorted(expected - set(observed))}; '
                         f'unmatched={sorted(set(observed) - expected)}; '
                         'use --tree-tip-map for renamed OrthoFinder tips')
    tree.ladderize(reverse=True)
    return tree


def plot_coverage(rows, out, height, tree, kind, label_width, marker_fraction=MARKER_FRACTION):
    """Use the same row coordinates and layout for both primary figures."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import StrMethodFormatter, PercentFormatter

    if tree is not None:
        lookup = {r['sample']: r for r in rows}
        rows = [lookup[t.name] for t in tree.get_terminals()]
    n = len(rows)
    height = height or max(4.0, 2.1 + .40*n)
    tree_width = 2.4 if tree is not None else .10
    # retain one tree and a shared row coordinate system for both panels
    widths = [tree_width, label_width, 6.8, 3.5, 3.1] if kind == 'orthogroup' else [tree_width, label_width, 8.2]
    fig, axes = plt.subplots(
        1, len(widths), sharey=True, figsize=(sum(widths), height),
        gridspec_kw={'width_ratios': widths, 'wspace': .12 if kind == 'orthogroup' else .04})
    tax, labels, ax = axes[:3]
    labels.set_xlim(0, 1)
    labels.set_axis_off()
    tax.set_axis_off()
    if tree is not None:
        y = {tip: i for i, tip in enumerate(tree.get_terminals())}
        depths = tree.depths(unit_branch_lengths=True)
        xmax = max(depths.values()) or 1
        for node in tree.find_clades(order='postorder'):
            if node.is_terminal():
                tax.plot([depths[node], xmax+.15], [y[node]]*2,
                         color='#CBD5E1', lw=.7, ls=':')
            else:
                low, high = min(y[c] for c in node.clades), max(y[c] for c in node.clades)
                y[node] = (low + high)/2
                tax.plot([depths[node]]*2, [low, high], color='#475569', lw=1.1)
                for child in node.clades:
                    tax.plot([depths[node], depths[child]], [y[child]]*2,
                             color='#475569', lw=1.1)
        tax.set_xlim(-.15, xmax+.2)
        tax.set_title('Species tree', loc='left', fontsize=10)
        tax.text(.5, -.055, 'Topology only', transform=tax.transAxes,
                 ha='center', fontsize=8, color='#64748B')
    for i, row in enumerate(rows):
        # species name with the sample ID (input file prefix) in italics beneath; the ID alone when unnamed
        if row['label'] != row['sample']:
            labels.text(0, i - .19, row['label'], va='center', fontsize=9)
            labels.text(0, i + .21, row['sample'], va='center', fontsize=7.5, style='italic', color='#475569')
        else:
            labels.text(0, i, row['sample'], va='center', fontsize=9, style='italic')
    if kind == 'symbol':
        specs = [('unique_symbols', 'Distinct symbols', '#236B8E'),
                 ('extra_symbol_copies', 'Excess symbol occurrences', '#66B2A5'),
                 ('candidate_named', 'Reference-supported unnamed', '#E9B949'),
                 ('remaining_unnamed', 'Other unnamed / placeholder', '#E5E7EB')]
        maximum = max(r['total_genes'] for r in rows) or 1
        title = 'Annotation symbol coverage — CDS-bearing genes'
        subtitle = 'Distinct symbols / currently named models / CDS-bearing models'
        note = ('Excess occurrences = named models minus distinct case-insensitive symbols; not a duplication estimate.\n'
                'Reference-supported unnamed: concordant named orthologues in ≥2 reference samples; not assigned.')
        xlabel = 'Genes / distinct symbols'
        stem = 'symbol_counts'
        denom = [1]*n
        ax.set_xlim(0, maximum*1.43)
        ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    else:
        specs = [('single_copy', 'Single copy', '#236B8E'),
                 ('multiple_copies', 'Multiple copies', '#66B2A5'),
                 ('rescuable', 'Rescuable', '#E9B949'),
                 ('unresolved', 'Unresolved', '#C75C5C')]
        title = 'Reference-relative orthogroup completeness'
        share = 'all' if marker_fraction == 1 else f'≥{marker_fraction*100:g}% of'
        subtitle = f'A  |  Relative coverage ({share} other assemblies single copy)'
        note = 'Rescuable: confident symbol-linked genomic candidate; unresolved includes unsearched groups. Presence does not establish full-length completeness.'
        xlabel = 'Conserved orthogroup coverage'
        stem = 'orthogroup_completeness'
        denom = [r['markers'] or 1 for r in rows]
        ax.set_xlim(0, 1.37)
        ax.set_xticks([0,.25,.5,.75,1])
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    left = [0.0]*n
    for key, label, color in specs:
        values = [r[key]/d for r,d in zip(rows, denom)]
        ax.barh(range(n), values, left=left, height=.70, color=color, label=label)
        left = [a+b for a,b in zip(left, values)]
    for i, row in enumerate(rows):
        if kind == 'symbol':
            text = f"{row['unique_symbols']:,} / {row['named_genes']:,} / {row['total_genes']:,}"
            xpos = row['total_genes'] + maximum*.015
        else:
            m = row['markers']
            present = (row['single_copy'] + row['multiple_copies'])/m if m else 0
            text = f'{present:.1%} present · n={m:,}' if m else 'No eligible markers'
            xpos = 1.015
        ax.text(xpos, i, text, va='center', fontsize=8)
    if kind == 'orthogroup':
        from matplotlib.ticker import MaxNLocator
        counts_ax, numbers_ax = axes[3:]
        left = [0]*n
        for key, label, color in specs[1:]:
            values = [r[key] for r in rows]
            counts_ax.barh(range(n), values, left=left, height=.70, color=color)
            left = [a+b for a,b in zip(left, values)]
        counts_ax.set_xlim(0, max(1, max(left))*1.05)
        counts_ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        counts_ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        counts_ax.set_title('B  |  Absolute counts', loc='left', fontsize=9, color='#4B5563', pad=10)
        counts_ax.set_xlabel('Non-single-copy orthogroups')
        counts_ax.tick_params(axis='y', left=False, labelleft=False)
        counts_ax.set_axisbelow(True)
        counts_ax.grid(axis='x', color='#E5E7EB', linewidth=.6)
        for side in ('top','right','left'):
            counts_ax.spines[side].set_visible(False)
        numbers_ax.set_xlim(0, 1)
        numbers_ax.set_axis_off()
        for j, (key, short, color) in enumerate(zip(
                [s[0] for s in specs], ['Single', 'Multi', 'Rescue', 'Unres.'], [s[2] for s in specs])):
            x = .23 + j*.25
            numbers_ax.text(x, 1.015, short, transform=numbers_ax.transAxes,
                            ha='right', va='bottom', fontsize=8, color=color, weight='bold')
            for i, row in enumerate(rows):
                numbers_ax.text(x, i, f"{row[key]:,}" if row['markers'] else '—',
                                ha='right', va='center', fontsize=8)
    ax.set_ylim(n-.5, -.5)
    ax.tick_params(axis='y', left=False, labelleft=False)
    ax.set_xlabel(xlabel)
    ax.set_title(subtitle, loc='left', fontsize=9, color='#4B5563', pad=10)
    ax.set_axisbelow(True)
    ax.grid(axis='x', color='#E5E7EB', linewidth=.6)
    for side in ('top','right','left'):
        ax.spines[side].set_visible(False)
    fig.suptitle(title, x=.035, y=.98, ha='left', weight='bold', fontsize=15)
    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc='lower center', ncol=4, frameon=False,
               fontsize=9, bbox_to_anchor=(.5, .65/height))
    fig.text(.035, .11/height, note, fontsize=8, color='#64748B', ha='left')
    fig.subplots_adjust(left=.035, right=.98, top=1-.95/height, bottom=1.35/height)
    for suffix in ('pdf','png'):
        fig.savefig(out / (stem + '.' + suffix), dpi=220, bbox_inches='tight')
    plt.close(fig)


def naming_candidates(genes, groups, translated, pairs):
    """Conservative evidence for naming existing CDS models, not assignments."""
    candidates = {}
    for ds, records in genes.items():
        for gid, g in records.items():
            if not g['has_cds'] or g['symbol'] or gid not in translated[ds]:
                continue
            og = groups.get((ds, gid))
            if not og:
                continue
            votes = defaultdict(set)
            for ref, hit in pairs.get((ds, gid), ()):
                if ref == ds or hit not in translated.get(ref, ()):
                    continue
                if groups.get((ref, hit)) != og:
                    continue
                name = genes[ref][hit]['symbol']
                if name:
                    votes[name.casefold()].add(ref)
            if len(votes) != 1:
                continue
            name, donors = next(iter(votes.items()))
            # don't override a conflicting native candidate symbol
            native = {v.casefold() for v in g.get('symbol_candidates', [])}
            if len(donors) >= 2 and (not native or native == {name}):
                candidates[ds, gid] = {'sample': ds, 'gene_id': gid, 'orthogroup': og,
                                      'candidate_symbol_casefold': name,
                                      'supporting_samples': ';'.join(sorted(donors))}
    return candidates


def qualifying_rescue(record, groups, translated):
    """Map a confident unannotated-locus candidate to its actual donor orthogroup."""
    ds, ref, gid = (record.get(k) for k in ('sample','source','source_gene_id'))
    if ds not in translated or ref == ds or gid not in translated.get(ref, ()):
        return None
    og = groups.get((ref, gid))
    if not og or record.get('confident') is not True:
        return None
    status = record.get('status', '')
    if not status or status.startswith('annotated'):
        return None
    if record.get('frameshifts') != 0 or record.get('stop_codons') != 0:
        return None
    if record.get('confident_loci') != 1 or record.get('multiple_loci_review') is not False:
        return None
    # require explicit overlap evidence; missing fields do not mean no overlap
    for k in ('overlap_genes','any_exonic_overlap','unknown_strand_overlap'):
        if not isinstance(record.get(k), dict) or record[k]:
            return None
    if record.get('target_gene_ids'):
        return None
    start, end = record.get('start'), record.get('end')
    if (not record.get('seqid') or record.get('strand') not in ('+','-')
            or not isinstance(start,int) or not isinstance(end,int) or not 1 <= start <= end):
        return None
    return ds, og


def orthogroup_coverage(genes, groups, translated, rescue_records, metadata, out, marker_fraction=MARKER_FRACTION):
    """Leave-one-assembly-out single-copy markers (90% of references by default); count each OG once."""
    samples = list(genes)
    if len(samples) < 2:
        raise ValueError('orthogroup coverage requires at least two samples')
    counts, members = defaultdict(Counter), defaultdict(lambda: defaultdict(list))
    for (ds, gid), og in groups.items():
        if og and gid in translated.get(ds, ()):
            counts[og][ds] += 1
            members[og][ds].append(gid)
    rescued, symbol_status = defaultdict(list), {}
    for r in rescue_records:
        if r.get('symbol') and r.get('status'):
            symbol_status[r.get('sample'), r['symbol'].casefold()] = r['status']
        key = qualifying_rescue(r, groups, translated)
        if key is not None and counts[key[1]][key[0]] == 0:
            rescued[key].append(r)
    # count qualifying hits once; reject conflicting locations for the same OG
    supported = {}
    for key, hits in rescued.items():
        loci = {(r['seqid'], r['strand']) for r in hits}
        if len(loci) == 1 and max(r['start'] for r in hits) <= min(r['end'] for r in hits):
            supported[key] = hits
    def reference_symbols(ds, og):
        # symbols the other assemblies give this orthogroup, most widely used first
        votes, spelling = defaultdict(set), {}
        for ref, gids in members[og].items():
            for gid in gids if ref != ds else ():
                name = genes[ref].get(gid, {}).get('symbol', '')
                if name:
                    votes[name.casefold()].add(ref)
                    spelling.setdefault(name.casefold(), name)
        return [(spelling[k], len(v)) for k, v in sorted(votes.items(), key=lambda kv: (-len(kv[1]), kv[0]))]

    result, details, hits_out, gaps = [], [], [], []
    order = {'unresolved': 0, 'rescuable': 1, 'multiple_copies': 2}
    # number of other assemblies that must hold the orthogroup exactly once; the epsilon absorbs float error
    required = max(1, math.ceil(marker_fraction*(len(samples)-1) - 1e-9))
    for ds in samples:
        stats = Counter()
        for og, copies in sorted(counts.items()):
            ref_single = sum(copies[ref] == 1 for ref in samples if ref != ds)
            if ref_single < required:
                continue
            n = copies[ds]
            status = ('single_copy' if n == 1 else 'multiple_copies' if n > 1 else
                      'rescuable' if (ds, og) in supported else 'unresolved')
            stats[status] += 1
            details.append({'sample': ds, 'orthogroup': og, 'copies': n,
                            'reference_single_copy': ref_single, 'reference_samples': len(samples)-1,
                            'status': status})
            if status != 'single_copy':
                names = reference_symbols(ds, og)
                hits = supported.get((ds, og), [])
                gaps.append({'sample': ds, 'label': metadata[ds]['label'], 'status': status,
                             'symbol': names[0][0] if names else '', 'orthogroup': og,
                             'references_with_symbol': names[0][1] if names else 0,
                             'reference_single_copy': ref_single, 'reference_samples': len(samples)-1,
                             'other_symbols': ';'.join(name for name, _ in names[1:]),
                             # symbol-level evidence separates searched-and-not-found from never searched
                             'symbol_evidence': symbol_status.get((ds, names[0][0].casefold()), '') if names else '',
                             'copies': n, 'gene_ids': ';'.join(sorted(members[og][ds])),
                             'rescue_locus': (f"{hits[0]['seqid']}:{min(r['start'] for r in hits)}-"
                                              f"{max(r['end'] for r in hits)}({hits[0]['strand']})") if hits else ''})
            if status == 'rescuable':
                for r in supported[ds, og]:
                    hits_out.append({'sample': ds, 'orthogroup': og, **{k: r.get(k,'') for k in
                       ('symbol','source','source_gene_id','seqid','start','end','strand','coverage','identity','status')}})
        markers = sum(stats.values())
        row = {'sample': ds, 'label': metadata[ds]['label'], 'markers': markers}
        for key in ('single_copy','multiple_copies','rescuable','unresolved'):
            row[key] = stats[key]
            row[key + '_fraction'] = stats[key]/markers if markers else ''
        row['marker_fraction'] = marker_fraction
        result.append(row)
    table(out / 'orthogroup_completeness.tsv', list(result[0]), result)
    table(out / 'orthogroup_completeness_detail.tsv',
          ['sample','orthogroup','copies','reference_single_copy','reference_samples','status'], details)
    # the non-single-copy bars of the completeness figure as a readable gene list, one block per sample
    gaps.sort(key=lambda r: (samples.index(r['sample']), order[r['status']], not r['symbol'], r['symbol'].casefold(), r['orthogroup']))
    table(out / 'orthogroup_gaps.tsv',
          ['sample','label','status','symbol','orthogroup','references_with_symbol','reference_single_copy',
           'reference_samples','other_symbols','symbol_evidence','copies','gene_ids','rescue_locus'], gaps)
    table(out / 'rescuable_orthogroup_hits.tsv',
          ['sample','orthogroup','symbol','source','source_gene_id','seqid','start','end','strand','coverage','identity','status'], hits_out)
    return result


ACCESSION = re.compile(r'GC[AF]_\d{9}\.\d+')
METADATA_FIELDS = ['sample', 'accession', 'common_name', 'scientific_name',
                   'assembly_name', 'label', 'metadata_source']


def describe(obj):
    """Common, scientific and assembly names from either NCBI JSON key style."""
    # data packages use camelCase keys; `datasets summary` prints snake_case
    org = obj.get('organism') or {}
    assm = obj.get('assemblyInfo') or obj.get('assembly_info') or {}
    return (org.get('commonName') or org.get('common_name') or '',
            org.get('organismName') or org.get('organism_name') or '',
            assm.get('assemblyName') or assm.get('assembly_name') or '')


def assembly_metadata(data, cache_dir):
    """Resolve display labels only; never change internal sample identifiers."""
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    records, pending, sample_accessions = {}, set(), {}
    reason = 'NCBI returned no organism record'

    def accept(text, accession):
        # cached JSON may be pretty-printed; NCBI downloads use JSON Lines
        try:
            objects = [json.loads(text)]
        except ValueError:
            objects = []
            for line in text.splitlines():
                try:
                    objects.append(json.loads(line))
                except ValueError:
                    continue
        for obj in objects:
            if isinstance(obj, dict) and obj.get('accession') == accession and any(describe(obj)[:2]):
                return obj
        return None

    for ds, entry in data.items():
        # only recognize an explicit accession prefix; custom labels stay unchanged
        accession = ds.split('_', 2)
        accession = '_'.join(accession[:2])
        if not ACCESSION.fullmatch(accession):
            continue
        sample_accessions[ds] = accession
        if accession in records:
            continue
        cached = cache_dir / (accession + '.json')
        obj = None
        try:
            if cached.is_file():
                obj = accept(cached.read_text(), accession)
            if obj is None:
                sidecar = Path(entry['annotation']).parent / (accession + '.download.json')
                if sidecar.is_file():
                    downloaded = json.loads(sidecar.read_text())
                    obj = accept(downloaded.get('assembly_data_report', ''), accession)
        except (OSError, ValueError, TypeError, AttributeError) as exc:
            say(f'WARNING: {accession}: metadata cache unavailable: {exc}')
        if obj is None:
            pending.add(accession)
        else:
            records[accession] = obj

    if pending and shutil.which('datasets'):
        try:
            response = subprocess.run(
                ['datasets', 'summary', 'genome', 'accession', *sorted(pending), '--as-json-lines'],
                capture_output=True, text=True, timeout=60, check=True)
            for accession in sorted(pending):
                obj = accept(response.stdout, accession)
                if obj is not None:
                    records[accession] = obj
        except (OSError, subprocess.SubprocessError, ValueError, UnicodeError) as exc:
            reason = f'lookup failed: {exc}'
    elif pending:
        reason = 'the NCBI datasets command is not on PATH'
    for accession, obj in records.items():
        try:
            json_write(cache_dir / (accession + '.json'), obj)
        except OSError as exc:
            say(f'WARNING: cannot cache {accession} metadata: {exc}')

    unresolved = sorted(set(sample_accessions.values()) - set(records))
    if unresolved:
        say(f'WARNING: no NCBI display metadata for {len(unresolved)} accession(s) ({reason}): '
            f'{", ".join(unresolved)}; their labels show the sample ID only')
    metadata = {}
    for ds in data:
        accession = sample_accessions.get(ds, '')
        obj = records.get(accession, {})
        common, scientific, assembly = describe(obj)
        # figures print the sample ID beneath this name, so the label need not be unique
        label = common[:1].upper() + common[1:] if common else scientific or ds
        metadata[ds] = dict(zip(METADATA_FIELDS, [ds, accession, common, scientific,
                            assembly, label, 'NCBI Datasets' if obj else 'sample ID']))
    return metadata


def repeated_symbol_audit(genes, groups, translated, out):
    """Audit repeated CDS symbols without inferring duplication or synonymy."""
    summary, detail = [], []
    for ds, records in genes.items():
        by_symbol = defaultdict(list)
        for gid, g in records.items():
            if g['has_cds'] and g['symbol']:
                by_symbol[g['symbol'].casefold()].append(gid)
        for symbol, ids in sorted(by_symbol.items()):
            if len(ids) < 2:
                continue
            og_by_gene = {gid: groups.get((ds, gid), '') if gid in translated[ds] else '' for gid in ids}
            ogs = sorted(set(og_by_gene.values()) - {''})
            missing = sum(not og for og in og_by_gene.values())
            # distinguish partial evidence from a fully resolved grouping
            status = ('different_orthogroups' if len(ogs) > 1 else
                      'no_orthogroup' if not ogs else
                      'partial_orthogroup_evidence' if missing else 'same_orthogroup')
            row = {'sample': ds, 'symbol_casefold': symbol, 'models': len(ids),
                   'excess_occurrences': len(ids)-1, 'orthogroups': len(ogs),
                   'models_without_orthogroup': missing, 'classification': status,
                   'orthogroup_ids': ';'.join(ogs)}
            summary.append(row)
            for gid in sorted(ids):
                g = records[gid]
                detail.append({**row, 'gene_id': gid, 'symbol': g['symbol'],
                               'orthogroup': og_by_gene[gid], 'translated': gid in translated[ds],
                               **{k: g[k] for k in ('seqid','start','end','strand','biotype')}})
    fields = ['sample','symbol_casefold','models','excess_occurrences','orthogroups',
              'models_without_orthogroup','classification','orthogroup_ids']
    table(out / 'repeated_symbol_audit.tsv', fields, summary)
    table(out / 'repeated_symbol_audit_detail.tsv', fields +
          ['gene_id','symbol','orthogroup','translated','seqid','start','end','strand','biotype'], detail)


def write_coverage(genes, out, metadata=None, height=None, species_tree=None, tip_map=None,
                   *, groups, translated, pairs, rescue_records, marker_fraction=MARKER_FRACTION):
    """Write reporting-only summaries without changing the all-gene evidence matrix."""
    top, figures, out = Path(out), Path(out) / FIGURES, Path(out) / EXTRAS
    for folder in (top, figures, out):
        folder.mkdir(parents=True, exist_ok=True)
    for name in LEGACY_TOP:
        (top / name).unlink(missing_ok=True)
    metadata = metadata or {ds: dict(zip(METADATA_FIELDS, [ds, '', '', '', '', ds, 'sample ID']))
                            for ds in genes}
    table(out / 'sample_metadata.tsv', METADATA_FIELDS, [metadata[ds] for ds in genes])
    rows, biotypes = [], []
    candidates = naming_candidates(genes, groups, translated, pairs)
    candidate_counts = Counter(ds for ds, gid in candidates)
    table(out / 'symbol_recovery_candidates.tsv',
          ['sample','gene_id','orthogroup','candidate_symbol_casefold','supporting_samples'],
          list(candidates.values()))

    def count(ds, scope, subset):
        symbols = [g['symbol'].casefold() for g in subset if g['symbol']]
        total, named, unique = len(subset), len(symbols), len(set(symbols))
        return {'sample': ds, 'label': metadata[ds]['label'], 'scope': scope,
                'total_genes': total, 'named_genes': named, 'unique_symbols': unique,
                'extra_symbol_copies': named - unique, 'unnamed_genes': total - named,
                'repeated_symbols': sum(n > 1 for n in Counter(symbols).values()),
                'models_with_repeated_symbol': sum(n for n in Counter(symbols).values() if n > 1)}

    for ds, records in genes.items():
        values = list(records.values())
        rows.append(count(ds, 'all_genes', values))
        rows.append(count(ds, 'CDS_bearing', [g for g in values if g['has_cds']]))
        rows.append(count(ds, 'protein_coding', [g for g in values if g['biotype'] == 'protein_coding']))
        by_type = defaultdict(list)
        for g in values:
            by_type[g['biotype']].append(g)
        for kind, subset in sorted(by_type.items()):
            biotypes.append(count(ds, kind, subset))
    table(out / 'symbol_counts.tsv', list(rows[0]), rows)
    table(out / 'symbol_counts_biotype.tsv', list(rows[0]), biotypes)
    coding = [r for r in rows if r['scope'] == 'CDS_bearing']
    for r in coding:
        r['candidate_named'] = candidate_counts[r['sample']]
        r['remaining_unnamed'] = r['unnamed_genes'] - r['candidate_named']
    table(out / 'symbol_coverage_cds.tsv', list(coding[0]), coding)
    repeated_symbol_audit(genes, groups, translated, out)
    orthogroups = orthogroup_coverage(genes, groups, translated, rescue_records, metadata, out, marker_fraction)
    (out / 'orthogroup_gaps.tsv').replace(top / 'orthogroup_gaps.tsv')
    tree = None
    if species_tree is not None:
        try:
            tree = load_species_tree(species_tree, genes, tip_map)
        except (ImportError, OSError, ValueError, KeyError) as exc:
            say(f'WARNING: cannot draw species tree: {exc}; writing ungrouped plots')
    if tree is not None:
        from Bio import Phylo
        Phylo.write(tree, str(out / 'coverage_species_tree.nwk'), 'newick')
        table(out / 'coverage_tree_order.tsv', ['order', 'sample', 'label'],
              [{'order': i, 'sample': tip.name, 'label': metadata[tip.name]['label']}
               for i, tip in enumerate(tree.get_terminals(), 1)])
    else:
        for name in ('coverage_species_tree.nwk', 'coverage_tree_order.tsv'):
            (out / name).unlink(missing_ok=True)
    label_width = max(2.4, .080*max(len(r['label']) for r in coding), .068*max(len(r['sample']) for r in coding))
    plot_coverage(coding, figures, height, tree, 'symbol', label_width)
    plot_coverage(orthogroups, figures, height, tree, 'orthogroup', label_width, marker_fraction)
    return orthogroups


def read_report_inputs(results, genes):
    """Read existing matrix, retaining only orthology links needed for naming."""
    groups, pairs = {}, {}
    translated = {ds: set() for ds in genes}
    # some gene-matrix cells can be very large for expanded families
    csv.field_size_limit(sys.maxsize)
    with open(located(results, 'gene_matrix.tsv'), newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        seen = set()
        for row in reader:
            ds, gid = row['dataset'], row['gene_id']
            key = ds, gid
            if key in seen or gid not in genes[ds]:
                raise ValueError(f'inconsistent gene matrix row: {key}')
            seen.add(key)
            if int(row['protein_length']) <= 0:
                continue
            translated[ds].add(gid)
            if row['orthogroup']:
                groups[key] = row['orthogroup']
            if genes[ds][gid]['has_cds'] and not genes[ds][gid]['symbol']:
                links = set()
                for ref in genes:
                    if ref != ds and row[ref + '_status'].startswith('ortholog_'):
                        links.update((ref, hit['gene_id']) for hit in json.loads(row[ref + '_match']))
                pairs[key] = links
        if len(seen) != sum(map(len, genes.values())):
            raise ValueError('gene matrix does not cover the completed gene inventories')
    return groups, translated, pairs


def read_rescue_records(results):
    with open(located(results, 'symbol_evidence.jsonl')) as handle:
        for line in handle:
            if line.strip():
                yield json.loads(line)


CLADE_COLUMNS = ['symbol', 'status', 'target_gene_ids', 'target_symbols', 'single_copy_in_clade'] + MISSING_COLUMNS[6:]


def clade_symbols(outdir, target, between, prefix, exclude=(), pattern='', overwrite=False):
    """Status in one sample of every symbol carried by all annotations below a species-tree node."""
    outdir, prefix = Path(outdir).resolve(), Path(prefix).resolve()
    manifest = json.loads((outdir / 'scan.json').read_text())
    entries = manifest['samples']
    for name in [target, *between, *exclude]:
        if name not in entries:
            raise ValueError(f'unknown sample {name}; choose from {sorted(entries)}')
    if len(set(between)) != 2:
        raise ValueError('--between needs two different samples; the node is their most recent common ancestor')
    outputs = [Path(str(prefix) + suffix) for suffix in ('.clade_symbols.tsv', '.clade_summary.tsv')]
    results = outdir / manifest['results']
    protected = [outdir / 'results', outdir / 'work', outdir / 'logs', results.resolve()]
    if any(prefix.parent == p or p in prefix.parents for p in protected):
        raise ValueError('choose an output prefix outside the scan results and work directories')
    if not overwrite and any(p.exists() for p in outputs):
        raise ValueError(f'outputs exist for {prefix}; use --overwrite or another prefix')
    if digest(results / 'complete.json') != manifest['results_receipt_sha256']:
        raise ValueError('results receipt does not match completed scan manifest')
    # the tree drawn on the scan's figures, so a clade can be read off them
    tree_path = located(results, 'coverage_species_tree.nwk')
    if not tree_path.is_file():
        tree_path = find_species_tree(outdir / manifest['orthology'])
    if tree_path is None:
        raise ValueError('the scan has no species tree to define a clade')
    members = [tip.name for tip in load_species_tree(tree_path, entries).common_ancestor(*between).get_terminals()]
    inventories, names, spelling = {}, {}, {}
    for ds in dict.fromkeys(members + [target]):
        folder = outdir / entries[ds]['prepared']
        if not (folder / 'complete.json').is_file() or digest(folder / 'genes.json') != entries[ds]['genes_sha256']:
            raise ValueError(f'{ds}: prepared gene inventory does not match completed scan manifest')
        inventories[ds] = json.loads((folder / 'genes.json').read_text())
        names[ds] = defaultdict(list)
        for gid, gene in inventories[ds].items():
            symbol = usable(gene, pattern)[0]
            if symbol:
                names[ds][symbol.casefold()].append(gid)
                spelling.setdefault(symbol.casefold(), symbol)
    # the target never defines the set it is tested against, and an unnamed annotation cannot define one
    others = [ds for ds in members if ds != target and ds not in exclude]
    references = [ds for ds in others if names[ds]]
    if not references:
        raise ValueError('no annotation with symbols is left below that node to define the shared set')
    shared = sorted(set.intersection(*(set(names[ds]) for ds in references)))
    marker, evidence = json.dumps(target), {}
    with open(located(results, 'symbol_evidence.jsonl')) as handle:
        for line in handle:
            if marker in line:
                record = json.loads(line)
                if record['sample'] == target:
                    evidence[record['symbol'].casefold()] = record
    rows = []
    for key in shared:
        result = {k: v for k, v in evidence.get(key, {'status': 'not_recorded'}).items() if k not in ('symbol', 'sample')}
        ids = result.get('target_gene_ids', list(result.get('overlap_genes', {})))
        rows.append({'symbol': spelling[key], 'status': result['status'], 'target_gene_ids': ';'.join(ids),
                     'target_symbols': ';'.join(inventories[target][g]['symbol'] for g in ids),
                     'single_copy_in_clade': 'yes' if all(len(names[ds][key]) == 1 for ds in references) else 'no',
                     **{k: result.get(k, '') for k in MISSING_COLUMNS[6:-1]}, 'evidence': json.dumps(result, sort_keys=True)})
    statuses = Counter(r['status'] for r in rows)
    summary = [{'section': 'clade', 'item': item, 'value': value} for item, value in (
        ('node', 'most recent common ancestor of ' + ' and '.join(between)),
        ('annotations_below_node', ';'.join(members)), ('defining_annotations', ';'.join(references)),
        ('excluded_by_request', ';'.join(ds for ds in members if ds in exclude)),
        ('skipped_without_symbols', ';'.join(ds for ds in others if ds not in references)),
        ('target', target), ('target_below_node', 'yes' if target in members else 'no'),
        ('shared_symbols', len(rows)), ('single_copy_in_clade', sum(r['single_copy_in_clade'] == 'yes' for r in rows)))]
    summary += [{'section': 'target_status', 'item': status, 'value': n, 'percent': round(100*n/len(rows), 2)}  # rows is non-empty whenever a status exists
                for status, n in sorted(statuses.items(), key=lambda kv: (-kv[1], kv[0]))]
    prefix.parent.mkdir(parents=True, exist_ok=True)
    table(outputs[0], CLADE_COLUMNS, rows)
    table(outputs[1], ['section', 'item', 'value', 'percent'], summary)
    say(f'clade below the common ancestor of {between[0]} and {between[1]}: {len(members)} annotations; '
        f'{len(references)} define the shared set' + (f'; {len(others) - len(references)} without symbols skipped' if len(others) > len(references) else ''))
    say(f'{len(rows):,} symbols are carried by all of them; in {target}:')
    for status, n in sorted(statuses.items(), key=lambda kv: (-kv[1], kv[0])):
        say(f'  {status}: {n:,}')
    if statuses['outside_rescue_scope']:
        say(f"note: {statuses['outside_rescue_scope']:,} symbols were not searched by this scan (it used --rescue-scope universal, the default before 0.2.1); a scan with the current default searches them")
    say(f'complete: {outputs[0]} / {outputs[1].name}')
    return rows


def refresh_coverage(outdir, destination=None, height=None, species_tree=None, tip_map=None,
                     marker_fraction=MARKER_FRACTION):
    """Read only completed scan inventories; write outside the signed results stage."""
    outdir = Path(outdir).resolve()
    manifest = json.loads((outdir / 'scan.json').read_text())
    data, genes = {}, {}
    for ds, entry in manifest['samples'].items():
        folder = outdir / entry['prepared']
        path = folder / 'genes.json'
        if not (folder / 'complete.json').is_file() or digest(path) != entry['genes_sha256']:
            raise ValueError(f'{ds}: prepared gene inventory does not match completed scan manifest')
        genes[ds] = json.loads(path.read_text())
        data[ds] = entry['inputs']
    destination = Path(destination).resolve() if destination else outdir / 'coverage'
    protected = [outdir / 'results', outdir / 'work', outdir / 'logs',
                 (outdir / manifest['results']).resolve()]
    if destination == outdir or any(destination == p or p in destination.parents for p in protected):
        raise ValueError('choose a separate coverage directory; do not modify cached stage outputs')
    metadata = assembly_metadata(data, outdir / 'metadata' / 'ncbi')
    if species_tree is None:
        species_tree = find_species_tree(outdir / manifest['orthology'])
        if species_tree is None:
            exported = located(outdir / manifest['results'], 'coverage_species_tree.nwk')
            if exported.is_file():
                species_tree = exported
            else:
                say('WARNING: no unique retained species tree found; use --species-tree')
    else:
        # explicit tree inputs should fail clearly rather than silently fall back
        load_species_tree(species_tree, genes, tip_map)
    results = outdir / manifest['results']
    if digest(results / 'complete.json') != manifest['results_receipt_sha256']:
        raise ValueError('results receipt does not match completed scan manifest')
    groups, translated, pairs = read_report_inputs(results, genes)
    orthogroups = write_coverage(genes, destination, metadata, height, species_tree, tip_map,
                                 groups=groups, translated=translated, pairs=pairs,
                                 rescue_records=read_rescue_records(results), marker_fraction=marker_fraction)
    # the missing-symbol tables follow from the scan's recorded evidence; no search is repeated
    missing, found = write_missing(destination, read_rescue_records(results), genes)
    write_summary(destination, genes, translated, missing, found, orthogroups)
    say(f'coverage reports written to {destination}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='regenerate coverage figures from a completed OrthoAudit scan')
    parser.add_argument('--outdir', type=Path, required=True, help='completed scan directory')
    parser.add_argument('--destination', type=Path, help='separate output directory (default: outdir/coverage)')
    parser.add_argument('--figure-height', type=float)
    parser.add_argument('--marker-fraction', type=marker_fraction, default=MARKER_FRACTION,
                        help='share of the other assemblies that must hold an orthogroup exactly once [0.9]')
    parser.add_argument('--species-tree', type=Path, help='rooted Newick tree with sample IDs as tips')
    parser.add_argument('--tree-tip-map', type=Path, help='TSV with tree_tip and sample columns')
    args = parser.parse_args()
    refresh_coverage(args.outdir, args.destination, args.figure_height,
                     args.species_tree, args.tree_tip_map, args.marker_fraction)
