import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from orthoaudit.annotation import inventory, load
from orthoaudit.common import AuditError, digest
from orthoaudit.inputs import download, discover
from test_core import gene


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        self.bin = self.d / 'bin'
        self.bin.mkdir()
        script = Path(__file__).with_name('fake_tools.py').read_text().replace('#!/usr/bin/env python3', '#!' + sys.executable, 1)
        for name in ['gffread', 'orthofinder', 'diamond', 'mcl', 'fastme', 'miniprot', 'datasets']:
            p = self.bin / name
            p.write_text(script)
            p.chmod(0o755)
        self.calls = self.d / 'calls.jsonl'
        self.env = {**os.environ, 'PATH': str(self.bin) + os.pathsep + os.environ['PATH'],
                    'FAKE_CALLS': str(self.calls), 'PYTHONPATH': str(Path(__file__).resolve().parents[1] / 'src')}
        self.inputs = self.d / 'inputs'
        self.inputs.mkdir()
        for ds in ('A', 'B', 'C'):
            if ds == 'A':
                text = gene('a1', 'OLD') + gene('a2', 'LOC111', 101)
            else:
                text = gene(ds.lower()+'1', 'GOOD') + gene(ds.lower()+'2', 'MISSING', 101) + gene(ds.lower()+'3', 'LOST', 201)
            with gzip.open(self.inputs / (ds + '.gff3.gz'), 'wt') as handle:
                handle.write(text)
            (self.inputs / (ds + '.fa')).write_text('>chr1\n' + 'ATG'*1000 + '\n')
        self.out = self.d / 'out'
        self.scan = ['scan', '--inputs', str(self.inputs), '--outdir', str(self.out), '--threads', '2']

    def tearDown(self):
        self.tmp.cleanup()

    def run_cli(self, args, success=True, extra_env=None):
        p = subprocess.run([sys.executable, '-m', 'orthoaudit'] + args, env={**self.env, **(extra_env or {})}, capture_output=True, text=True)
        if success:
            self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        else:
            self.assertNotEqual(p.returncode, 0)
        return p

    def read(self, path):
        with open(path) as handle:
            return list(csv.DictReader(handle, delimiter='\t'))

    def test_end_to_end_and_resume_after_cleanup(self):
        self.run_cli(self.scan)
        missing = {r['symbol']: r for r in self.read(self.out / 'results/missing/A.conserved_all_asm.tsv')}
        self.assertEqual(missing['GOOD']['status'], 'annotated_different_symbol')
        self.assertEqual(missing['MISSING']['status'], 'unannotated_hit')
        self.assertEqual(missing['LOST']['status'], 'no_detectable_sequence')
        self.assertEqual(missing['MISSING']['donors_tested'], '2')
        self.assertFalse(list(self.out.rglob('WorkingDirectory')))
        self.assertTrue((self.out / 'results/figures/symbol_counts.pdf').stat().st_size > 1000)
        old_calls = self.calls.read_text()
        receipt = digest(self.out / 'results/complete.json')
        proc = subprocess.run([sys.executable, '-m', 'orthoaudit.report', '--outdir', str(self.out)],
                              env=self.env, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertEqual(digest(self.out / 'results/complete.json'), receipt)
        for name in ('figures/orthogroup_completeness.pdf', 'figures/orthogroup_completeness.png', 'summary.tsv', 'orthogroup_gaps.tsv',
                     'extras/repeated_symbol_audit.tsv', 'extras/repeated_symbol_audit_detail.tsv', 'missing/A.any_asm.tsv'):
            self.assertTrue((self.out / 'coverage' / name).is_file(), name)
        self.assertEqual(self.calls.read_text(), old_calls)
        self.run_cli(self.scan)
        self.assertEqual(self.calls.read_text(), old_calls)
        self.assertEqual(json.loads((self.out / 'work/rescue_A/queries.json').read_text())['distinct_sequences'], 2)
        prefix = self.d / 'named' / 'A'
        cmd = ['assign', '--scan', str(self.out), '--sample', 'A', '--out-prefix', str(prefix), '--id-prefix', 'GALGAL_']
        self.run_cli(cmd)
        named = self.read(Path(str(prefix) + '.symbols.tsv'))
        self.assertEqual(named[0]['gene_symbol'], 'OLD')
        self.assertEqual(named[0]['gene_id'], 'GALGAL_000001')
        self.assertEqual(set(load(Path(str(prefix)+'.gff3')).genes), {'GALGAL_000001', 'GALGAL_000002'})
        previous = digest(Path(str(prefix)+'.gff3'))
        self.run_cli(cmd)
        self.assertEqual(digest(Path(str(prefix)+'.gff3')), previous)
        self.assertEqual(self.calls.read_text(), old_calls)
        self.run_cli(cmd + ['--seed', '999'], success=False)
        self.assertEqual(digest(Path(str(prefix)+'.gff3')), previous)
        self.run_cli(cmd + ['--seed', '999', '--overwrite'])
        self.run_cli(cmd + ['--override-native'], success=False)
        self.run_cli(cmd + ['--override-native', '--overwrite'])
        self.assertEqual(self.read(Path(str(prefix) + '.symbols.tsv'))[0]['gene_symbol'], 'GOOD')
        self.assertEqual(self.calls.read_text(), old_calls)

    def test_failed_tool_is_not_completed_and_can_retry(self):
        p = self.run_cli(self.scan, success=False, extra_env={'FAIL_TOOL': 'orthofinder'})
        self.assertIn('exited 9', p.stderr)
        self.assertFalse((self.out / 'work/orthology/complete.json').exists())
        before = [json.loads(x)[0] for x in self.calls.read_text().splitlines()]
        self.run_cli(self.scan)
        after = [json.loads(x)[0] for x in self.calls.read_text().splitlines()]
        self.assertEqual(before.count('gffread'), after.count('gffread'))
        self.assertEqual(after.count('orthofinder'), 2)

    def orthofinder_calls(self):
        return [c for c in map(json.loads, self.calls.read_text().splitlines()) if c[0] == 'orthofinder']

    def test_long_outdir_runs_orthofinder_through_short_alias(self):
        # deep project directories push OrthoFinder's FastME inputs past 256 characters
        out = self.d / ('p' * 120) / ('q' * 100) / 'out'
        p = self.run_cli(['scan', '--inputs', str(self.inputs), '--outdir', str(out), '--threads', '2'])
        self.assertIn('short alias', p.stderr)
        call = self.orthofinder_calls()[0]
        target = call[call.index('-o') + 1]
        self.assertLess(len(target), 60)
        self.assertFalse(Path(target).parent.exists())
        self.assertTrue((out / 'work/orthology/complete.json').is_file())
        missing = {r['symbol']: r['status'] for r in self.read(out / 'results/missing/A.conserved_all_asm.tsv')}
        self.assertEqual(missing['MISSING'], 'unannotated_hit')

    def test_failed_orthofinder_keeps_completed_search_and_resumes(self):
        failed = self.out / 'work/orthofinder_failed'
        p = self.run_cli(self.scan, success=False, extra_env={'FAIL_ORTHOFINDER_TREES': '1'})
        self.assertIn('retained OrthoFinder results', p.stderr)
        self.assertTrue((failed / 'orthoaudit_failed.json').is_file())
        self.assertFalse((self.out / 'work/orthology/complete.json').exists())
        p = self.run_cli(self.scan)
        self.assertIn('resuming retained OrthoFinder run', p.stderr)
        first, second = self.orthofinder_calls()
        self.assertIn('-f', first)
        self.assertIn('-b', second)
        self.assertNotIn('-f', second)
        self.assertFalse(failed.exists())
        self.assertFalse(list(self.out.rglob('WorkingDirectory')))
        missing = {r['symbol']: r['status'] for r in self.read(self.out / 'results/missing/A.conserved_all_asm.tsv')}
        self.assertEqual(missing['MISSING'], 'unannotated_hit')

    def test_retained_search_is_discarded_when_proteomes_change(self):
        self.run_cli(self.scan, success=False, extra_env={'FAIL_ORTHOFINDER_TREES': '1'})
        with gzip.open(self.inputs / 'A.gff3.gz', 'at') as handle:
            handle.write(gene('a3', 'NEW', 201))
        p = self.run_cli(self.scan)
        self.assertIn('discarded retained OrthoFinder results', p.stderr)
        self.assertTrue(all('-f' in call for call in self.orthofinder_calls()))
        self.assertFalse((self.out / 'work/orthofinder_failed').exists())

    def test_unnamed_annotation_is_not_a_reference_for_missing_symbols(self):
        # A carries no symbols at all (like an EVM annotation); B leaves one gene unnamed that C calls LOST
        with gzip.open(self.inputs / 'A.gff3.gz', 'wt') as handle:
            handle.write(gene('a1', '') + gene('a2', '', 101))
        with gzip.open(self.inputs / 'B.gff3.gz', 'wt') as handle:
            handle.write(gene('b1', 'GOOD') + gene('b2', 'MISSING', 101) + gene('b3', '', 201))
        self.run_cli(self.scan)
        missing = {ds: self.read(self.out / f'results/missing/{ds}.conserved_all_asm.tsv') for ds in 'ABC'}
        # B is compared with C alone: the unnamed annotation no longer empties its table
        self.assertEqual([(r['symbol'], r['status'], r['references_with_symbol'], r['target_gene_ids']) for r in missing['B']],
                         [('LOST', 'annotated_without_symbol', '1', 'b3')])
        # the unnamed annotation gets the symbols that every named annotation carries, with evidence
        self.assertEqual({r['symbol']: r['status'] for r in missing['A']},
                         {'GOOD': 'annotated_without_symbol', 'MISSING': 'unannotated_hit'})
        self.assertEqual(missing['C'], [])
        # the report refresh rebuilds the same tables from the finished scan, and takes another marker threshold
        target = self.d / 'refreshed'
        proc = subprocess.run([sys.executable, '-m', 'orthoaudit.report', '--outdir', str(self.out),
                               '--destination', str(target), '--marker-fraction', '1'],
                              env=self.env, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertEqual(self.read(target / 'missing/A.conserved_all_asm.tsv'), missing['A'])
        self.assertEqual(self.read(target / 'missing/B.conserved_all_asm.tsv'), missing['B'])
        self.assertEqual(self.read(target / 'extras/missing_all_other_species.tsv'), missing['A'] + missing['B'])
        self.assertEqual({r['marker_fraction'] for r in self.read(target / 'extras/orthogroup_completeness.tsv')}, {'1.0'})
        self.assertEqual({r['marker_fraction'] for r in self.read(self.out / 'results/extras/orthogroup_completeness.tsv')}, {'0.9'})

    def add_rare_symbols(self):
        # C alone carries ONLYC (its protein finds nothing) and RAREC (its protein hits unannotated sequence)
        with gzip.open(self.inputs / 'C.gff3.gz', 'at') as handle:
            handle.write(gene('c4', 'ONLYC', 301) + gene('c5', 'RAREC', 501))

    def test_results_layout_and_any_asm_tables(self):
        self.add_rare_symbols()
        self.run_cli(self.scan)
        results = self.out / 'results'
        self.assertEqual(sorted(p.name for p in results.iterdir() if not p.name.startswith('.')),
                         ['complete.json', 'extras', 'figures', 'missing', 'orthogroup_gaps.tsv', 'summary.tsv'])
        self.assertEqual(sorted(p.name for p in (results / 'figures').iterdir()),
                         ['orthogroup_completeness.pdf', 'orthogroup_completeness.png', 'symbol_counts.pdf', 'symbol_counts.png'])
        self.assertEqual(sorted(p.name for p in (results / 'missing').iterdir()),
                         sorted(ds + s for ds in 'ABC' for s in ('.any_asm.tsv', '.conserved_all_asm.tsv')))
        for name in ('symbol_matrix.tsv', 'gene_matrix.tsv', 'symbol_evidence.jsonl', 'missing_all_other_species.tsv',
                     'orthogroup_completeness.tsv', 'coverage_species_tree.nwk'):
            self.assertTrue((results / 'extras' / name).is_file(), name)
        # every symbol A lacks, however few annotations carry it; searched by default
        rows = self.read(results / 'missing/A.any_asm.tsv')
        self.assertEqual(list(rows[0]), ['sample', 'symbol', 'annotations_with_symbol', 'other_named_annotations', 'status',
                                         'target_gene_ids', 'target_symbols', 'seqid', 'start', 'end', 'strand', 'coverage',
                                         'identity', 'annotations', 'reference_gene_ids'])
        self.assertEqual([(r['symbol'], r['annotations_with_symbol'], r['other_named_annotations'], r['status'], r['annotations'],
                           r['reference_gene_ids']) for r in rows],
                         [('GOOD', '2', '2', 'annotated_different_symbol', 'B;C', 'b1;c1'),
                          ('LOST', '2', '2', 'no_detectable_sequence', 'B;C', 'b3;c3'),
                          ('MISSING', '2', '2', 'unannotated_hit', 'B;C', 'b2;c2'),
                          ('ONLYC', '1', '2', 'no_detectable_sequence', 'C', 'c4'),
                          ('RAREC', '1', '2', 'unannotated_hit', 'C', 'c5')])
        self.assertEqual([(r['target_gene_ids'], r['target_symbols']) for r in rows if r['symbol'] == 'GOOD'], [('a1', 'OLD')])
        self.assertEqual([(r['seqid'], r['start'], r['end'], r['strand']) for r in rows if r['symbol'] == 'RAREC'], [('chr1', '401', '490', '+')])
        text = (results / 'missing/A.any_asm.tsv').read_text()
        self.assertNotIn('{', text)
        self.assertNotIn('"', text)
        # the conserved table keeps only symbols carried by every other named annotation
        self.assertEqual([r['symbol'] for r in self.read(results / 'missing/A.conserved_all_asm.tsv')], ['GOOD', 'LOST', 'MISSING'])
        self.assertEqual([(r['symbol'], r['status'], r['annotations']) for r in self.read(results / 'missing/B.any_asm.tsv')],
                         [('OLD', 'annotated_different_symbol', 'A'), ('ONLYC', 'no_detectable_sequence', 'C'), ('RAREC', 'unannotated_hit', 'C')])
        self.assertEqual(self.read(results / 'missing/B.conserved_all_asm.tsv'), [])
        summary = {r['sample']: r for r in self.read(results / 'summary.tsv')}
        self.assertEqual((summary['A']['missing_symbols_present_in_all_others'], summary['A']['missing_symbols_present_in_any_other']), ('3', '5'))
        self.assertEqual(summary['C']['missing_symbols_present_in_any_other'], '1')
        completeness = {r['sample']: r for r in self.read(results / 'extras/orthogroup_completeness.tsv')}
        for ds in 'ABC':
            self.assertEqual(summary[ds]['marker_orthogroups'], completeness[ds]['markers'])
            self.assertEqual(summary[ds]['orthogroups_unresolved'], completeness[ds]['unresolved'])

    def test_universal_scope_leaves_rare_symbols_unsearched(self):
        self.add_rare_symbols()
        self.run_cli(self.scan + ['--rescue-scope', 'universal'])
        rows = {r['symbol']: r['status'] for r in self.read(self.out / 'results/missing/A.any_asm.tsv')}
        self.assertEqual(rows, {'GOOD': 'annotated_different_symbol', 'LOST': 'no_detectable_sequence', 'MISSING': 'unannotated_hit',
                                'ONLYC': 'outside_rescue_scope', 'RAREC': 'outside_rescue_scope'})

    def test_scan_written_with_the_flat_layout_still_serves_clade_and_refresh(self):
        self.run_cli(self.scan)
        results = self.out / 'results'
        expected = self.read(results / 'missing/A.conserved_all_asm.tsv')
        # a scan from before 0.2.1: supporting files at the top of results/, per-sample tables named <sample>.tsv
        for path in list((results / 'extras').iterdir()):
            path.replace(results / path.name)
        (results / 'extras').rmdir()
        prefix = self.d / 'clades' / 'old'
        self.run_cli(['clade', '--scan', str(self.out), '--target', 'A', '--between', 'B', 'C', '--out-prefix', str(prefix)])
        self.assertEqual({r['symbol']: r['status'] for r in self.read(Path(str(prefix) + '.clade_symbols.tsv'))},
                         {'GOOD': 'annotated_different_symbol', 'LOST': 'no_detectable_sequence', 'MISSING': 'unannotated_hit'})
        # a refresh into a directory holding an earlier flat refresh replaces those files with the current layout
        target = self.d / 'refreshed'
        (target / 'missing').mkdir(parents=True)
        for name in ('missing/A.tsv', 'symbol_counts.png', 'orthogroup_completeness.tsv', 'missing_all_other_species.tsv'):
            (target / name).write_text('stale')
        (target / 'notes.txt').write_text('mine')
        proc = subprocess.run([sys.executable, '-m', 'orthoaudit.report', '--outdir', str(self.out), '--destination', str(target)],
                              env=self.env, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertEqual(sorted(p.name for p in target.iterdir()), ['extras', 'figures', 'missing', 'notes.txt', 'orthogroup_gaps.tsv', 'summary.tsv'])
        self.assertEqual(sorted(p.name for p in (target / 'missing').iterdir()),
                         sorted(ds + s for ds in 'ABC' for s in ('.any_asm.tsv', '.conserved_all_asm.tsv')))
        self.assertEqual(self.read(target / 'missing/A.conserved_all_asm.tsv'), expected)
        self.assertEqual([r['symbol'] for r in self.read(target / 'missing/A.any_asm.tsv')], ['GOOD', 'LOST', 'MISSING'])

    def test_no_rescue_never_claims_absence(self):
        self.run_cli(self.scan + ['--no-rescue'])
        missing = {r['symbol']: r['status'] for r in self.read(self.out / 'results/missing/A.conserved_all_asm.tsv')}
        self.assertEqual(missing['LOST'], 'not_searched')
        self.assertEqual(missing['MISSING'], 'not_searched')

    def test_annotation_change_invalidates_preflight(self):
        self.run_cli(self.scan)
        path = self.inputs / 'A.gff3.gz'
        with gzip.open(path, 'rt') as handle:
            text = handle.read().replace('gene_symbol=OLD', 'gene_symbol=GOOD')
        with gzip.open(path, 'wt') as handle:
            handle.write(text)
        self.run_cli(self.scan)
        missing = {r['symbol'] for r in self.read(self.out / 'results/missing/A.conserved_all_asm.tsv')}
        self.assertNotIn('GOOD', missing)

    def test_assign_ignores_placeholder_names_and_writes_a_summary(self):
        self.run_cli(self.scan)
        base = ['assign', '--scan', str(self.out), '--sample', 'A', '--id-prefix', 'GALGAL_']
        # the scan accepted OLD as A's own name; excluding it at assign time lets the ortholog name the gene
        prefix = self.d / 'named' / 'no_old'
        p = self.run_cli(base + ['--out-prefix', str(prefix), '--exclude-symbol-regex', '^OLD$'])
        first = self.read(Path(str(prefix) + '.symbols.tsv'))[0]
        self.assertEqual((first['gene_symbol'], first['original_symbol'], first['symbol_excluded']), ('GOOD', 'OLD', '["OLD"]'))
        self.assertTrue(first['symbol_status'].startswith('nearest_ortholog'))
        self.assertIn('1 existing names were ignored', p.stderr)
        summary = self.read(Path(str(prefix) + '.summary.tsv'))
        self.assertEqual({(r['section'], r['item']): r['genes'] for r in summary if r['section'] in ('transferred_from', 'excluded')},
                         {('transferred_from', 'B'): '1', ('transferred_from', 'C'): '0', ('excluded', 'placeholder_names_ignored'): '1'})
        self.assertEqual(sum(int(r['genes']) for r in summary if r['section'] == 'outcome'), 2)
        for suffix in ('.summary.png', '.summary.pdf', '.repeated_symbols.tsv'):
            self.assertTrue(Path(str(prefix) + suffix).is_file())
        # excluded names are not transferred from references either
        prefix = self.d / 'named' / 'no_old_no_good'
        self.run_cli(base + ['--out-prefix', str(prefix), '--exclude-symbol-regex', '^(OLD|GOOD)$'])
        first = self.read(Path(str(prefix) + '.symbols.tsv'))[0]
        self.assertEqual((first['gene_symbol'], first['symbol_status']), ('', 'unresolved'))

    def test_clade_reports_target_status_for_symbols_shared_below_a_node(self):
        self.run_cli(self.scan)                       # tree ((A,B),C); A: OLD; B and C: GOOD, MISSING, LOST
        base = ['clade', '--scan', str(self.out)]
        prefix = self.d / 'clades' / 'A_in_all'

        def run(extra, name, **kwargs):
            return self.run_cli(base + ['--out-prefix', str(self.d / 'clades' / name)] + extra, **kwargs)

        def statuses(name):
            return {r['symbol']: r['status'] for r in self.read(self.d / 'clades' / (name + '.clade_symbols.tsv'))}

        # the ancestor of B and C is the root; A is the target, so B and C define the shared set
        p = run(['--target', 'A', '--between', 'B', 'C'], 'A_in_all')
        self.assertEqual(statuses('A_in_all'), {'GOOD': 'annotated_different_symbol', 'LOST': 'no_detectable_sequence',
                                                'MISSING': 'unannotated_hit'})
        rows = self.read(Path(str(prefix) + '.clade_symbols.tsv'))
        self.assertEqual([(r['target_gene_ids'], r['target_symbols'], r['single_copy_in_clade']) for r in rows if r['symbol'] == 'GOOD'],
                         [('a1', 'OLD', 'yes')])
        summary = {(r['section'], r['item']): r['value'] for r in self.read(Path(str(prefix) + '.clade_summary.tsv'))}
        self.assertEqual((summary['clade', 'annotations_below_node'], summary['clade', 'defining_annotations'],
                          summary['clade', 'target_below_node'], summary['clade', 'shared_symbols']), ('A;B;C', 'B;C', 'yes', '3'))
        self.assertEqual(summary['target_status', 'unannotated_hit'], '1')
        self.assertIn('3 symbols are carried by all of them', p.stderr)
        # a narrower node: A and B share nothing, and the target C sits outside it
        run(['--target', 'C', '--between', 'A', 'B'], 'C_vs_AB')
        self.assertEqual(statuses('C_vs_AB'), {})
        summary = {(r['section'], r['item']): r['value'] for r in self.read(self.d / 'clades' / 'C_vs_AB.clade_summary.tsv')}
        self.assertEqual((summary['clade', 'annotations_below_node'], summary['clade', 'target_below_node']), ('A;B', 'no'))
        # with A left out, B alone defines the set, and C carries all of it
        run(['--target', 'C', '--between', 'A', 'B', '--exclude', 'A'], 'C_vs_B')
        self.assertEqual(statuses('C_vs_B'), {'GOOD': 'present', 'LOST': 'present', 'MISSING': 'present'})
        # placeholder exclusion applies to the shared set
        run(['--target', 'A', '--between', 'B', 'C', '--exclude-symbol-regex', '^LOST$'], 'A_no_lost')
        self.assertEqual(set(statuses('A_no_lost')), {'GOOD', 'MISSING'})
        # refusals: existing outputs, output inside the scan, a node that needs two samples, unknown names
        self.assertIn('outputs exist', run(['--target', 'A', '--between', 'B', 'C'], 'A_in_all', success=False).stderr)
        run(['--target', 'A', '--between', 'B', 'C', '--overwrite'], 'A_in_all')
        p = self.run_cli(base + ['--target', 'A', '--between', 'B', 'C', '--out-prefix', str(self.out / 'results' / 'x')], success=False)
        self.assertIn('outside the scan results', p.stderr)
        self.assertIn('two different samples', run(['--target', 'A', '--between', 'B', 'B'], 'bad', success=False).stderr)
        self.assertIn('unknown sample Z', run(['--target', 'Z', '--between', 'B', 'C'], 'bad', success=False).stderr)

    def test_clade_skips_annotations_without_symbols(self):
        with gzip.open(self.inputs / 'B.gff3.gz', 'wt') as handle:
            handle.write(gene('b1', '') + gene('b2', '', 101) + gene('b3', '', 201))
        self.run_cli(self.scan)
        prefix = self.d / 'clades' / 'A_in_all'
        p = self.run_cli(['clade', '--scan', str(self.out), '--target', 'A', '--between', 'B', 'C', '--out-prefix', str(prefix)])
        self.assertIn('1 without symbols skipped', p.stderr)
        summary = {(r['section'], r['item']): r['value'] for r in self.read(Path(str(prefix) + '.clade_summary.tsv'))}
        self.assertEqual((summary['clade', 'defining_annotations'], summary['clade', 'skipped_without_symbols']), ('C', 'B'))
        self.assertEqual({r['symbol'] for r in self.read(Path(str(prefix) + '.clade_symbols.tsv'))}, {'GOOD', 'MISSING', 'LOST'})
        # nothing is left to define a set when the only other annotation below the node is unnamed
        p = self.run_cli(['clade', '--scan', str(self.out), '--target', 'A', '--between', 'A', 'B',
                          '--out-prefix', str(self.d / 'clades' / 'none')], success=False)
        self.assertIn('no annotation with symbols is left', p.stderr)

    def test_assigned_annotation_reads_back_without_placeholder_symbols(self):
        # A has two unnamed genes; assign names one from its ortholog and leaves the other with its new ID as label
        with gzip.open(self.inputs / 'A.gff3.gz', 'wt') as handle:
            handle.write(gene('a1', '') + gene('a2', '', 101))
        self.run_cli(self.scan)
        prefix = self.d / 'named' / 'A.named'
        self.run_cli(['assign', '--scan', str(self.out), '--sample', 'A', '--out-prefix', str(prefix), '--id-prefix', 'NEWID_'])
        rows = {r['gene_id']: (r['gene_name'], r['gene_symbol']) for r in self.read(Path(str(prefix) + '.symbols.tsv'))}
        self.assertEqual(rows, {'NEWID_000001': ('GOOD', 'GOOD'), 'NEWID_000002': ('NEWID_000002', '')})
        # scanning the assigned files again must not count that fallback label as a gene symbol
        for suffix in ('.gff3', '.gtf'):
            names = {g: r['symbol'] for g, r in inventory(load(Path(str(prefix) + suffix))).items()}
            self.assertEqual(names, {'NEWID_000001': 'GOOD', 'NEWID_000002': ''}, suffix)

    def test_preflight_warns_about_identifier_like_names(self):
        with gzip.open(self.inputs / 'A.gff3.gz', 'wt') as handle:
            handle.write(''.join(gene(f'a{i}', f'ZZTOP{i:05d}', 1 + 100*(i - 1)) for i in range(1, 21)) +
                         gene('a21', 'ENSGALG00010011577', 2001) + gene('a22', 'HOXC13', 2101))
        p = self.run_cli(self.scan + ['--preflight-only'])
        self.assertIn('20 gene names that look like serial identifiers are counted as symbols', p.stderr)
        self.assertIn(r"--exclude-symbol-regex '^(?:ZZTOP\d+)$'", p.stderr)
        report = json.loads((self.out / 'preflight.json').read_text())['samples']
        self.assertEqual(report['A']['identifier_like_symbols'], {'ZZTOP#': {'count': 20, 'examples': ['ZZTOP00001', 'ZZTOP00002', 'ZZTOP00003']}})
        self.assertEqual(report['B']['identifier_like_symbols'], {})
        # the suggested pattern removes them; Ensembl stable IDs never count as symbols
        other = self.d / 'out_excluded'
        p = self.run_cli(['scan', '--inputs', str(self.inputs), '--outdir', str(other), '--preflight-only',
                          '--exclude-symbol-regex', r'^(?:ZZTOP\d+)$'])
        self.assertNotIn('serial identifiers', p.stderr)
        genes = json.loads((other / 'work/prepared/A/genes.json').read_text())
        self.assertEqual({g['symbol'] for g in genes.values()}, {'', 'HOXC13'})

    def test_assign_rejects_tampered_cache(self):
        self.run_cli(self.scan)
        (self.out / 'work/prepared/A/genes.json').write_text('{}')
        p = self.run_cli(['assign', '--scan', str(self.out), '--sample', 'A', '--out-prefix', str(self.d/'named')], success=False)
        self.assertIn('cache changed', p.stderr)

    def test_require_exons_rejects_before_publication(self):
        path = self.inputs / 'A.gff3.gz'
        with gzip.open(path, 'rt') as handle:
            text = ''.join(line for line in handle if '\texon\t' not in line)
        with gzip.open(path, 'wt') as handle:
            handle.write(text)
        self.run_cli(self.scan)
        prefix = self.d / 'must_not_publish'
        result = self.run_cli(['assign', '--scan', str(self.out), '--sample', 'A', '--out-prefix', str(prefix),
                              '--require-exons'], success=False)
        self.assertIn('lack exons', result.stderr)
        self.assertFalse(Path(str(prefix) + '.gff3').exists())

    def test_download_reuse_and_partial_pair_guard(self):
        folder = self.d / 'download'
        with patch.dict(os.environ, self.env):
            download('GCF_036370855.1', folder, self.d / 'download.log')
            before = self.calls.read_text()
            download('GCF_036370855.1', folder, self.d / 'download.log')
            self.assertEqual(self.calls.read_text(), before)
            self.assertEqual(set(discover(folder)[0]), {'GCF_036370855.1'})
            (folder / 'GCF_036370855.1.gff.gz').unlink()
            with self.assertRaisesRegex(AuditError, 'incomplete'):
                download('GCF_036370855.1', folder, self.d / 'download.log')


if __name__ == '__main__':
    unittest.main()
