import csv
import io
import json
import math
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from orthoaudit.common import MARKER_FRACTION
from orthoaudit.report import assembly_metadata, repeated_symbol_audit, plot_coverage, orthogroup_coverage


class ReportTests(unittest.TestCase):
    def test_repeated_symbols(self):
        def gene(symbol, cds=True):
            return dict(symbol=symbol, has_cds=cds, seqid='chr1', start=1,
                        end=90, strand='+', biotype='protein_coding')
        genes = {'A': {str(i): gene(s) for i, s in enumerate(
            ['X','x','Y','Y','Z','Z','W','W','X','unique'])}}
        genes['A']['8']['has_cds'] = False
        groups = {('A','0'):'OG1', ('A','1'):'OG1', ('A','2'):'OG2',
                  ('A','3'):'OG3', ('A','4'):'OG4'}
        translated = {'A': {'0','1','2','3','4','6'}}
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            repeated_symbol_audit(genes, groups, translated, out)
            with open(out / 'repeated_symbol_audit.tsv') as fh:
                rows = {r['symbol_casefold']: r for r in csv.DictReader(fh, delimiter='\t')}
            self.assertEqual({s:r['classification'] for s,r in rows.items()},
                             {'x':'same_orthogroup','y':'different_orthogroups',
                              'z':'partial_orthogroup_evidence','w':'no_orthogroup'})
            self.assertEqual(sum(int(r['excess_occurrences']) for r in rows.values()), 4)
            with open(out / 'repeated_symbol_audit_detail.tsv') as fh:
                self.assertEqual(len(list(csv.DictReader(fh, delimiter='\t'))), 8)

    def test_display_labels(self):
        # `datasets summary` prints snake_case keys; downloaded data packages use camelCase
        records = [{'accession': 'GCF_016699485.2', 'organism': {'common_name': 'chicken', 'organism_name': 'Gallus gallus'},
                    'assembly_info': {'assembly_name': 'bGalGal1.mat.broiler.GRCg7b'}},
                   {'accession': 'GCF_000002315.6', 'organism': {'commonName': 'chicken', 'organismName': 'Gallus gallus'},
                    'assemblyInfo': {'assemblyName': 'GRCg6a'}},
                   {'accession': 'GCF_030867145.1', 'organism': {'organism_name': 'Opisthocomus hoazin'},
                    'assembly_info': {'assembly_name': 'bOpiHoa1.hap1'}}]
        # common name, else scientific name, else the sample ID; figures add the sample ID beneath a name
        expected = {'GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic': 'Chicken',
                    'GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_curated.v1': 'Chicken',
                    'GCF_000002315.6_GRCg6a_genomic': 'Chicken',
                    'GCF_030867145.1_bOpiHoa1.hap1_genomic': 'Opisthocomus hoazin',
                    'GCF_036370855.1_bDroNov1.hap1_genomic': 'GCF_036370855.1_bDroNov1.hap1_genomic',
                    'GCF_028389875.1': 'GCF_028389875.1',
                    'croc_custom.v6': 'croc_custom.v6'}
        data = {ds: {'annotation': '/nonexistent/annotation.gff'} for ds in expected}
        log = io.StringIO()
        with tempfile.TemporaryDirectory() as tmp, redirect_stderr(log), \
                patch('orthoaudit.report.shutil.which', return_value=None):
            for record in records:
                (Path(tmp) / (record['accession'] + '.json')).write_text(json.dumps(record))
            metadata = assembly_metadata(data, Path(tmp))
        self.assertEqual({ds: row['label'] for ds, row in metadata.items()}, expected)
        self.assertEqual(metadata['GCF_000002315.6_GRCg6a_genomic']['metadata_source'], 'NCBI Datasets')
        self.assertEqual(metadata['GCF_036370855.1_bDroNov1.hap1_genomic']['metadata_source'], 'sample ID')
        # one warning names the cause and the affected accessions
        self.assertEqual(log.getvalue().count('WARNING'), 1)
        self.assertIn('not on PATH', log.getvalue())
        self.assertIn('GCF_028389875.1, GCF_036370855.1', log.getvalue())

    def test_counts_plot(self):
        rows = [dict(sample='A', label='Assembly A', markers=100,
                     single_copy=91, multiple_copies=3, rescuable=2, unresolved=4),
                dict(sample='B', label='Assembly B', markers=0,
                     single_copy=0, multiple_copies=0, rescuable=0, unresolved=0)]
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            plot_coverage(rows, out, None, None, 'orthogroup', 2.4)
            for suffix in ('png','pdf'):
                self.assertGreater((out / ('orthogroup_completeness.'+suffix)).stat().st_size, 1000)

    def test_marker_fraction(self):
        # five assemblies; OG1 is single copy everywhere, OG2 is absent from E, OG3 exists in A and B only
        genes = {ds: {} for ds in 'ABCDE'}
        groups = {(ds, ds.lower() + '1'): 'OG1' for ds in 'ABCDE'}
        groups.update({(ds, ds.lower() + '2'): 'OG2' for ds in 'ABCD'})
        groups.update({(ds, ds.lower() + '3'): 'OG3' for ds in 'AB'})
        translated = {ds: {g for d, g in groups if d == ds} for ds in genes}
        metadata = {ds: {'label': ds} for ds in genes}

        def markers(fraction=None):
            with tempfile.TemporaryDirectory() as tmp:
                args = () if fraction is None else (fraction,)
                rows = orthogroup_coverage(genes, groups, translated, [], metadata, Path(tmp), *args)
            return {r['sample']: (r['markers'], r['unresolved']) for r in rows}

        # for A the references are B, C, D, E: OG2 is single copy in three of the four, OG3 in one
        self.assertEqual(markers()['A'], (1, 0))        # default 0.9 needs all four
        self.assertEqual(markers(1)['A'], (1, 0))
        self.assertEqual(markers(.75)['A'], (2, 0))
        self.assertEqual(markers(.25)['A'], (3, 0))
        # E lacks OG2, which all four of its references hold once
        self.assertEqual(markers(1)['E'], (2, 1))
        # the default reproduces the previous integer rule for any number of assemblies
        for n in range(2, 200):
            self.assertEqual(max(1, math.ceil(MARKER_FRACTION*(n-1) - 1e-9)), (9*(n-1) + 9)//10)

    def test_orthogroup_count_units(self):
        genes = {'A': {}, 'B': {}, 'C': {}}
        groups = {('A','a1'):'OG1', ('A','a2'):'OG1', ('B','b1'):'OG1', ('C','c1'):'OG1',
                  ('B','b2'):'OG2', ('C','c2'):'OG2'}
        translated = {ds: {g for d,g in groups if d == ds} for ds in genes}
        metadata = {ds: {'label':ds} for ds in genes}
        with tempfile.TemporaryDirectory() as tmp:
            rows = orthogroup_coverage(genes, groups, translated, [], metadata, Path(tmp))
        self.assertEqual(rows[0]['markers'], 2)
        # the same call with gene records and symbol evidence: the gap table names each group
        genes = {'A': {'a1': {'symbol': 'X1'}, 'a2': {'symbol': ''}}, 'B': {'b1': {'symbol': 'X1'}, 'b2': {'symbol': 'HOXC13'}},
                 'C': {'c1': {'symbol': 'x1'}, 'c2': {'symbol': 'HOXC13'}}}
        evidence = [{'sample': 'A', 'symbol': 'HOXC13', 'status': 'no_detectable_sequence'}]
        with tempfile.TemporaryDirectory() as tmp:
            orthogroup_coverage(genes, groups, translated, evidence, metadata, Path(tmp))
            with open(Path(tmp) / 'orthogroup_gaps.tsv', newline='') as handle:
                gaps = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual([(r['sample'], r['status'], r['symbol'], r['symbol_evidence'], r['gene_ids']) for r in gaps],
                         [('A', 'unresolved', 'HOXC13', 'no_detectable_sequence', ''),
                          ('A', 'multiple_copies', 'X1', '', 'a1;a2')])
        self.assertEqual(gaps[0]['references_with_symbol'], '2')
        # a confident unannotated locus turns the unresolved group into a rescuable one with its location
        hit = {'sample': 'A', 'symbol': 'HOXC13', 'status': 'unannotated_hit', 'source': 'B', 'source_gene_id': 'b2',
               'confident': True, 'frameshifts': 0, 'stop_codons': 0, 'confident_loci': 1, 'multiple_loci_review': False,
               'overlap_genes': {}, 'any_exonic_overlap': {}, 'unknown_strand_overlap': {},
               'seqid': 'chr1', 'strand': '+', 'start': 10, 'end': 90, 'coverage': 1.0, 'identity': .9}
        with tempfile.TemporaryDirectory() as tmp:
            orthogroup_coverage(genes, groups, translated, [hit], metadata, Path(tmp))
            with open(Path(tmp) / 'orthogroup_gaps.tsv', newline='') as handle:
                first = next(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual((first['status'], first['symbol'], first['symbol_evidence'], first['rescue_locus']),
                         ('rescuable', 'HOXC13', 'unannotated_hit', 'chr1:10-90(+)'))
        self.assertEqual(rows[0]['multiple_copies'], 1)
        self.assertEqual(rows[0]['unresolved'], 1)
        for r in rows:
            self.assertEqual(r['markers'], sum(r[k] for k in ('single_copy','multiple_copies','rescuable','unresolved')))
