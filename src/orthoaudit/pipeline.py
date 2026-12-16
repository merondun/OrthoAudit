"""Validated, restartable scan orchestration."""
import os
import re
import shutil
import sys
import threading
import time
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

from . import annotation as annotation_module
from .annotation import genome_lengths, identifier_like, inventory, load, translation_gff, write_normalized
from .common import AuditError, command, digest, fasta, json_read, json_write, lock, op, say, signature, stage, tool_info
from .inputs import resolve
from .orthology import build_orthology, load_compact
from . import report as report_module
from .report import build_reports, plan_queries, assembly_metadata
from .rescue import load_evidence, rescue_target
from .organelles import filter_inputs

@contextmanager
def processing(label):
    """Animate an indeterminate task in a terminal; keep redirected logs plain."""
    start = time.monotonic()
    stream = sys.stderr
    interactive = stream.isatty() and os.environ.get('TERM') != 'dumb'
    color = interactive and 'NO_COLOR' not in os.environ
    cyan = '\033[36m' if color else ''
    green = '\033[32m' if color else ''
    red = '\033[31m' if color else ''
    reset = '\033[0m' if color else ''
    stop = threading.Event()
    worker = None

    def animate():
        frames = ['[' + '.' * i + 'o' + '.' * (9 - i) + ']' for i in range(10)]
        frames += frames[-2:0:-1]
        i = 0
        while not stop.is_set():
            elapsed = time.monotonic() - start
            stream.write(f'\r\033[2K{cyan}{frames[i % len(frames)]}{reset} {label} ({elapsed:.1f}s)')
            stream.flush()
            i += 1
            stop.wait(0.10)

    if interactive:
        worker = threading.Thread(target=animate, daemon=True)
        worker.start()
    else:
        print(f'[RUN] {label}', file=stream, flush=True)
    ok = False
    try:
        yield
        ok = True
    finally:
        stop.set()
        if worker is not None:
            worker.join()
            stream.write('\r\033[2K')
        status = f'{green}[OK]{reset}' if ok else f'{red}[FAIL]{reset}'
        print(f'{status} {label} ({time.monotonic() - start:.1f}s)', file=stream, flush=True)


def feature_census(path):
    # keep classifications aligned with the installed annotation parser
    known = (annotation_module.GENES | annotation_module.TX | annotation_module.STRUCTURAL
             | getattr(annotation_module, 'NONGENIC', set())
             | {'CDS', 'exon', 'intron', 'five_prime_UTR', 'three_prime_UTR', 'UTR',
                'start_codon', 'stop_codon', 'pseudogenic_exon', 'coding_exon',
                'noncoding_exon', 'non_coding_exon'})
    counts = Counter()
    cds_phases = Counter()
    with op(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise AuditError(f'{path}:{number}: expected exactly nine tab-separated columns')
            counts[fields[2]] += 1
            if fields[2] == 'CDS':
                cds_phases[fields[7]] += 1
    cds_total = counts['CDS']
    missing = cds_phases['.'] + cds_phases['']
    invalid = sum(n for phase, n in cds_phases.items()
                  if phase not in {'0', '1', '2', '.', ''})
    return {'records': sum(counts.values()), 'feature_types': dict(sorted(counts.items())),
            'unclassified': {k: v for k, v in sorted(counts.items()) if k not in known},
            'cds_total': cds_total, 'cds_phase_counts': dict(sorted(cds_phases.items())),
            'cds_missing_phase': missing, 'cds_invalid_phase': invalid,
            'cds_missing_phase_percent': 100 * missing / cds_total if cds_total else 0.0}


def validate_cds_census(ds, census):
    # reject malformed coding annotations before expensive genome or graph validation
    total = census['cds_total']
    missing = census['cds_missing_phase']
    invalid = census['cds_invalid_phase']
    if not total:
        raise AuditError('No CDS features found. Protein orthology requires CDS annotations.')
    if missing or invalid:
        lines = [f'CDS features: {total:,}']
        if missing:
            lines.append(f'Missing CDS phases: {missing:,} ({100 * missing / total:.2f}%)')
        if invalid:
            lines.append(f'Invalid CDS phases: {invalid:,} ({100 * invalid / total:.2f}%)')
        lines.extend(['Annotation requires external correction.',
                      'Protein extraction cannot proceed safely.'])
        raise AuditError('\n'.join(lines))


def warn_identifier_like(samples):
    """Point out accepted symbols that look like serial identifiers, so they are a choice and not an accident."""
    frames = {}
    for ds, report in samples.items():
        for frame, found in report.get('identifier_like_symbols', {}).items():
            entry = frames.setdefault(frame, {'count': 0, 'samples': [], 'example': found['examples'][0]})
            entry['count'] += found['count']
            entry['samples'].append(ds)
    if not frames:
        return
    ranked = sorted(frames.items(), key=lambda kv: (-kv[1]['count'], kv[0]))
    say('=' * 78)
    say(f'WARNING: {sum(f["count"] for f in frames.values()):,} gene names that look like serial identifiers are counted as symbols')
    for frame, entry in ranked[:10]:
        say(f'  {entry["count"]:>7,}  {frame:<18} e.g. {entry["example"]:<20} in {", ".join(entry["samples"][:3])}'
            + (f' and {len(entry["samples"]) - 3} more' if len(entry['samples']) > 3 else ''))
    if len(ranked) > 10:
        say(f'  and {len(ranked) - 10} more patterns; preflight.json lists them for each sample')
    pattern = '|'.join(re.escape(frame).replace('\\#', r'\d+') for frame, _ in ranked[:10])
    say('  They are compared, reported as missing and transferred by assign like any other symbol.')
    say(f"  To leave them out, rerun with: --exclude-symbol-regex '^(?:{pattern})$'")
    say('=' * 78)


def prepare(out, ds, entry, args):
    with processing(f'{ds}: fingerprinting inputs'):
        deps = {k: {'path': str(p), 'sha256': digest(p)} for k, p in entry.items()}
        deps['exclude_symbol_regex'] = args.exclude_symbol_regex
        # invalidate prepared data when parser code or the preparation schema changes
        deps['annotation_parser_sha256'] = digest(Path(annotation_module.__file__))
        deps['prepare_schema'] = 2

    def build(temp):
        with processing(f'{ds}: reading genome sequence lengths'):
            lengths = genome_lengths(entry['genome'])
        with processing(f'{ds}: parsing annotation and validating parent graph'):
            model = load(entry['annotation'], lengths)
        with processing(f'{ds}: building gene inventory'):
            genes = inventory(model, args.exclude_symbol_regex)
        report = {'sample': ds, 'genes': len(genes), 'transcripts': len(model.transcripts),
                  'coding_genes': sum(g['has_cds'] for g in genes.values()), 'contigs': len(lengths),
                  'genome_bases': sum(lengths.values()), 'notices': dict(model.notices), 'inputs': deps,
                  'identifier_like_symbols': identifier_like({g['symbol'] for g in genes.values() if g['symbol']})}
        if not report['coding_genes']:
            raise AuditError(f'{ds}: no CDS-bearing gene models; protein orthology requires CDS annotations')
        with processing(f'{ds}: writing normalized annotation and inventory'):
            write_normalized(model, temp / 'annotation.gff3.gz')
            json_write(temp / 'genes.json', genes)
            json_write(temp / 'preflight.json', report)
            json_write(temp / 'contigs.json', lengths)
    folder = stage(out / 'work' / 'prepared' / ds, deps, build)
    report = json_read(folder / 'preflight.json')
    say(f"{ds}: {report['genes']:,} genes; {report['transcripts']:,} transcripts; {report['coding_genes']:,} coding genes")
    for notice, n in report['notices'].items():
        say(f'  {notice}: {n}')
    return folder


def extract(out, ds, prep, genome, args, versions):
    deps = {'preflight': digest(prep / 'complete.json'), 'gffread': versions['gffread'],
            'max_missing_protein_fraction': args.max_missing_protein_fraction}

    def build(temp):
        with processing(f'{ds}: loading normalized annotation'):
            model = load(prep / 'annotation.gff3.gz')
            genes = json_read(prep / 'genes.json')
        gff, fa, raw = temp / 'coding.gff3', temp / 'genome.fa', temp / 'raw.faa'
        with processing(f'{ds}: preparing coding transcripts'):
            mapping = translation_gff(model, gff)
        del model
        if not mapping:
            raise AuditError(f'{ds}: no CDS transcripts eligible for standard-code gffread translation; '
                             'inspect transl_table/transl_except annotations')
        # a local copy means gffread never writes an index beside user inputs
        with processing(f'{ds}: copying genome for gffread'):
            with op(genome) as src, open(fa, 'w') as dst:
                shutil.copyfileobj(src, dst, 8 << 20)
        with processing(f'{ds}: translating proteins with gffread'):
            command(['gffread', gff, '-g', fa, '-y', raw], out / 'logs' / f'gffread-{ds}.log')
        best, internal_stops = {}, 0
        for tx, sequence in fasta(raw):
            if tx not in mapping:
                raise AuditError(f'{ds}: gffread returned unknown transcript {tx}')
            seq = sequence.upper().replace('.', '*').rstrip('*')
            if '*' in seq:
                internal_stops += 1
            seq = seq.replace('*', 'X')
            if not seq or not set(seq) <= set('ACDEFGHIKLMNPQRSTVWYXBZJUO'):
                raise AuditError(f'{ds}/{tx}: invalid translated protein')
            gid = mapping[tx]
            if (len(seq), seq) > (len(best.get(gid, '')), best.get(gid, '')):
                best[gid] = seq
        coding_genes = {g for g, r in genes.items() if r['has_cds']}
        missing = sorted(coding_genes - best.keys())
        if not best or len(missing)/len(coding_genes) > args.max_missing_protein_fraction:
            raise AuditError(f'{ds}: {len(missing)}/{len(coding_genes)} coding genes lack a translated protein; '
                             'inspect gffread log or explicitly change --max-missing-protein-fraction')
        ids = {f'g{i:08d}': gid for i, gid in enumerate(sorted(best), 1)}
        with open(temp / 'proteins.fa', 'w') as handle:
            for safe, gid in ids.items():
                handle.write(f'>{safe}\n{best[gid]}\n')
        json_write(temp / 'ids.json', ids)
        json_write(temp / 'translation.json', {'proteins': len(best), 'coding_genes_without_protein': missing,
                                              'transcripts_with_internal_stops_converted_to_X': internal_stops})
        for p in (gff, fa, raw, Path(str(fa) + '.fai')):
            p.unlink(missing_ok=True)
    result = stage(out / 'work' / 'proteins' / ds, deps, build)
    info = json_read(result / 'translation.json')
    say(f"{ds}: {info['proteins']:,} representative proteins; {len(info['coding_genes_without_protein'])} coding genes without protein; "
        f"{info['transcripts_with_internal_stops_converted_to_X']} transcripts with internal stops")
    return result


def scan(args):
    out = args.outdir.resolve()
    with lock(out):
        data = resolve(args, out)
        source_data = data

        if args.exclude_organelles:
            data = filter_inputs(data, out)

        say(f'{len(data)} samples: ' + ', '.join(data))
        names = ['gffread'] + ([] if args.orthofinder_results else ['orthofinder', 'diamond', 'mcl', 'fastme'])
        if not args.no_rescue:
            names.append('miniprot')
        missing = [n for n in names if not shutil.which(n)]
        if missing:
            say(f'WARNING: missing tools: {", ".join(missing)}')
        preflight = {'samples': {}, 'feature_census': {}, 'errors': {}, 'missing_tools': missing,
                     'status': 'running'}
        preflight_path = out / 'preflight.json'
        json_write(preflight_path, preflight)
        expected_errors = (AuditError, OSError, EOFError, UnicodeError)
        # first inspect every annotation before constructing any full annotation graph
        say('=== preflight 1/2: feature classification ===')
        for i, (ds, entry) in enumerate(data.items(), 1):
            try:
                with processing(f'[{i}/{len(data)}] {ds}: counting feature types'):
                    census = feature_census(entry['annotation'])
                preflight['feature_census'][ds] = census
                say(f"{ds}: {census['records']:,} records; {len(census['feature_types'])} feature types")
                for kind, count in census['unclassified'].items():
                    say(f'  WARNING: unclassified feature {kind}: {count:,}')
                validate_cds_census(ds, census)
            except expected_errors as exc:
                preflight['errors'][ds] = {'stage': 'feature_census', 'message': str(exc)}
                say(f'[FAIL] {ds}\n' + '\n'.join(f'       {line}' for line in str(exc).splitlines()))
            json_write(preflight_path, preflight)
        # validate and cache successful samples even when another sample fails
        say('=== preflight 2/2: genome and annotation validation ===')
        prepared = {}
        for i, (ds, entry) in enumerate(data.items(), 1):
            if ds in preflight['errors']:
                say(f'[{i}/{len(data)}] {ds}: skipping invalid census input')
                continue
            say(f'[{i}/{len(data)}] {ds}: validating sample')
            try:
                folder = prepare(out, ds, entry, args)
                preflight['samples'][ds] = json_read(folder / 'preflight.json')
                prepared[ds] = folder
            except expected_errors as exc:
                preflight['errors'][ds] = {'stage': 'prepare', 'message': str(exc)}
                say(f'FAIL {ds}: {exc}')
            json_write(preflight_path, preflight)
        preflight['status'] = 'failed' if preflight['errors'] or missing else 'passed'
        json_write(preflight_path, preflight)
        say(f'preflight summary: {len(prepared)}/{len(data)} samples passed; '
            f'{len(preflight["errors"])} failed; {len(missing)} missing tools')
        warn_identifier_like(preflight['samples'])
        if preflight['status'] == 'failed':
            raise AuditError(f'preflight failed; inspect {preflight_path} for sample errors and missing tools')
        versions = tool_info(names)
        json_write(out / 'tool_versions.json', versions)
        if args.preflight_only:
            say(f'preflight passed; {preflight_path}')
            return
        proteins = {}
        say('=== protein extraction ===')
        for i, (ds, entry) in enumerate(data.items(), 1):
            say(f'[{i}/{len(data)}] {ds}: extracting representative proteins')
            proteins[ds] = extract(out, ds, prepared[ds], entry['genome'], args, versions)
        say('=== orthology inference ===')
        ortho = build_orthology(out, prepared, proteins, args, versions)
        pairs, groups = load_compact(ortho)
        genes = {d: json_read(p / 'genes.json') for d, p in prepared.items()}
        sequences = {}
        for ds, p in proteins.items():
            ids = json_read(p / 'ids.json')
            sequences[ds] = {ids[safe]: seq for safe, seq in fasta(p / 'proteins.fa')}
        evidence, rescue_paths = {}, {}
        if not args.no_rescue:
            say('=== rescue searches ===')
            queries = plan_queries(genes, sequences, pairs, args.rescue_scope)
            for i, (target, donor_queries) in enumerate(sorted(queries.items()), 1):
                say(f'[{i}/{len(queries)}] {target}: rescue search')
                path = rescue_target(out, target, data[target]['genome'], prepared[target], donor_queries, args, versions)
                evidence.update(load_evidence(path))
                rescue_paths[target] = path
        deps = {'prepared': {d: digest(p / 'complete.json') for d, p in prepared.items()},
                'proteins': {d: digest(p / 'complete.json') for d, p in proteins.items()},
                'orthology': digest(ortho / 'complete.json'), 'rescue': {d: digest(p / 'complete.json') for d, p in rescue_paths.items()},
                'scope': args.rescue_scope, 'no_rescue': args.no_rescue, 'figure_height': args.figure_height,
                'marker_fraction': args.marker_fraction}
        metadata = assembly_metadata(
            data, out / 'metadata' / 'ncbi'
        )

        deps['report_code_sha256'] = digest(
            Path(report_module.__file__)
        )

        deps['sample_metadata'] = metadata

        species_tree = report_module.find_species_tree(ortho)

        deps['species_tree_sha256'] = (
            digest(species_tree) if species_tree else None
        )

        say('=== generating reports ===')

        reports = stage(
            out / 'results',
            deps,
            lambda temp: build_reports(
                temp, genes, sequences, pairs,
                groups, evidence, args, metadata,
                species_tree=species_tree
            )
        )
        manifest = {'schema': 1, 'samples': {d: {'prepared': str(p.relative_to(out)),
                    'annotation_sha256': digest(p / 'annotation.gff3.gz'), 'genes_sha256': digest(p / 'genes.json'),
                    'inputs': {k: str(v) for k, v in data[d].items()}} for d, p in prepared.items()},
                    'orthology': str(ortho.relative_to(out)), 'orthology_receipt_sha256': digest(ortho / 'complete.json'),
                    'results': str(reports.relative_to(out)), 'results_receipt_sha256': digest(reports / 'complete.json')}
        json_write(out / 'scan.json', manifest)
        say(f'complete: {reports}/summary.tsv; orthogroup_gaps.tsv; figures/; missing/<sample>.any_asm.tsv and .conserved_all_asm.tsv; extras/')
