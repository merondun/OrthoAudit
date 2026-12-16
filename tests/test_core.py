import gzip
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from orthoaudit.annotation import attrs, attr_text, genome_lengths, identifier_like, inventory, load, translation_gff, valid_symbol, write_normalized
from orthoaudit.assign import decide, labels_for, renumber
from orthoaudit.common import AuditError, stage
from orthoaudit.inputs import discover
from orthoaudit.orthology import read_results
from orthoaudit.phylogeny import ranks
from orthoaudit.rescue import OverlapIndex, best_evidence, parse_hits


def row(kind, start, end, attributes, strand='+', phase='.'):
    return f'chr1\ttest\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}\n'


def gene(gid='g', symbol='ABC', start=1):
    return (row('gene', start, start+89, f'ID={gid};gene_symbol={symbol}') +
            row('mRNA', start, start+89, f'ID={gid}.t;Parent={gid}') +
            row('exon', start, start+89, f'Parent={gid}.t') +
            row('CDS', start, start+89, f'Parent={gid}.t', phase='0'))


class CoreTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, text, name='test.gff3'):
        p = self.d / name
        p.write_text(text)
        return p

    def test_gtf_inference_unsorted(self):
        p = self.write(row('CDS', 1, 90, 'gene_id "g"; transcript_id "t"; gene_name "ABC";', phase='0') +
                       row('exon', 1, 90, 'gene_id "g"; transcript_id "t"; tag "one"; tag "two";'), 'test.gtf')
        model = load(p, {'chr1': 100})
        self.assertEqual(set(model.genes), {'g'})
        self.assertEqual(set(model.transcripts), {'t'})
        self.assertEqual(inventory(model)['g']['symbol'], 'ABC')

    def test_encoded_parent_delimiters(self):
        text = gene('g%2C1')
        model = load(self.write(text))
        self.assertIn('g,1', model.genes)
        self.assertEqual(model.transcripts['g,1.t'].parents, ('g,1',))
        out = self.d / 'out.gff3'
        write_normalized(model, out)
        self.assertEqual(set(load(out).genes), {'g,1'})

    def test_orphan_rna_and_direct_gene_cds(self):
        model = load(self.write(row('tRNA', 200, 250, 'ID=rna-X') + row('gene', 1, 90, 'ID=g') +
                               row('CDS', 1, 90, 'Parent=g', phase='0')))
        self.assertIn('rna-X.gene', model.genes)
        self.assertIn('g.annotaudit_tx', model.transcripts)

    def test_missing_gene_parent_can_be_inferred(self):
        model = load(self.write(row('mRNA', 1, 90, 'ID=t;Parent=g') + row('CDS', 1, 90, 'Parent=t', phase='0')))
        self.assertIn('g', model.genes)

    def test_reject_dangling_parent(self):
        with self.assertRaisesRegex(AuditError, 'missing Parent'):
            load(self.write(gene() + row('exon', 2, 4, 'Parent=absent')))

    def test_reject_cycle(self):
        with self.assertRaisesRegex(AuditError, 'cyclic'):
            load(self.write(row('gene', 1, 90, 'ID=g;Parent=t') + row('mRNA', 1, 90, 'ID=t;Parent=g')))

    def test_reject_duplicate_gene(self):
        with self.assertRaisesRegex(AuditError, 'duplicate'):
            load(self.write(gene() + gene()))

    def test_reject_cross_gene_shared_child(self):
        with self.assertRaisesRegex(AuditError, 'shared across genes'):
            load(self.write(gene('g1') + gene('g2') + row('exon', 1, 20, 'Parent=g1.t,g2.t')))

    def test_multi_parent_same_gene(self):
        text = gene() + row('mRNA', 1, 90, 'ID=t2;Parent=g') + row('exon', 1, 20, 'ID=shared;Parent=g.t,t2')
        model = load(self.write(text))
        self.assertEqual(model.ancestors['shared'], {'g.t', 't2'})

    def test_gtf_repeated_child_id_is_not_hierarchy(self):
        text = row('exon', 1, 90, 'gene_id "g"; transcript_id "t1"; ID "shared";')
        text += row('exon', 1, 90, 'gene_id "g"; transcript_id "t2"; ID "shared";')
        model = load(self.write(text, 'same.gtf'))
        self.assertEqual(len(model.transcripts), 2)

    def test_multipart_cds(self):
        text = row('gene', 1, 90, 'ID=g') + row('mRNA', 1, 90, 'ID=t;Parent=g')
        text += row('CDS', 1, 30, 'ID=c;Parent=t', phase='0') + row('CDS', 61, 90, 'ID=c;Parent=t', phase='0')
        self.assertEqual(len(load(self.write(text)).rows), 4)

    def test_bounds_strand_and_phase(self):
        for text, lengths in [(gene(), {'other': 100}), (gene(), {'chr1': 20}),
                              (gene()+row('exon', 1, 10, 'Parent=g.t', strand='-'), None),
                              (gene().replace('\t0\t', '\t.\t'), None)]:
            with self.subTest(text=text[-60:]), self.assertRaises(AuditError):
                load(self.write(text), lengths)

    def test_score_and_embedded_fasta(self):
        text = gene().replace('\t.\t+\t', '\t1,000\t+\t') + '##FASTA\n>chr1\nATGC\n'
        model = load(self.write(text))
        self.assertEqual(model.genes['g'].attrs['original_score'], '1,000')
        self.assertTrue(model.notices['embedded_fasta_ignored_using_paired_genome'])

    def test_refseq_auxiliary_features_are_preserved(self):
        model = load(self.write(gene() + row('mobile_genetic_element', 200, 300, 'ID=mobile') +
                               row('origin_of_replication', 301, 330, 'ID=ori')))
        self.assertEqual(model.owners['mobile'], '')
        out = self.d / 'normalized.gff3'
        write_normalized(model, out)
        self.assertIn('origin_of_replication', out.read_text())

    def test_symbol_priority_and_placeholders(self):
        text = gene().replace('gene_symbol=ABC', 'gene_symbol=ABC;gene_name=ABC-L1;Name=g')
        self.assertEqual(inventory(load(self.write(text)))['g']['symbol'], 'ABC')
        text = gene().replace('gene_symbol=ABC', 'gene_symbol=GALGAL_0001')
        self.assertEqual(inventory(load(self.write(text)))['g']['symbol'], '')

    def test_lnc_cds_conflict(self):
        text = gene().replace('gene_symbol=ABC', 'gene_symbol=ABC;gene_biotype=lncRNA')
        with self.assertRaisesRegex(AuditError, 'lncRNA'):
            inventory(load(self.write(text)))

    def test_nonstandard_translation_excluded(self):
        model = load(self.write(gene().replace('Parent=g.t\n', 'Parent=g.t;transl_table=2\n')))
        self.assertEqual(translation_gff(model, self.d / 'translation.gff3'), {})

    def test_gtf_repeated_evidence_attributes_merge(self):
        evidence = ('db_xref "GeneID:1"; db_xref "CGNC:2"; gene_synonym "A1"; gene_synonym "A2"; '
                    'inference "COORDINATES: similar to AA sequence:RefSeq:NP_1.1"; '
                    'inference "EXISTENCE: alignment:Splign:2.1.0"; '
                    'transl_except "(pos:4..6,aa:Sec)"; transl_except "(pos:10..12,aa:Sec)";')
        p = self.write(row('CDS', 1, 90, 'gene_id "g"; transcript_id "t"; gene "ABC"; ' + evidence, phase='0') +
                       row('exon', 1, 90, 'gene_id "g"; transcript_id "t";') +
                       row('CDS', 101, 190, 'gene_id "h"; transcript_id "u"; gene "XYZ";', phase='0') +
                       row('exon', 101, 190, 'gene_id "h"; transcript_id "u";'), 'test.gtf')
        model = load(p, {'chr1': 200})
        merged = model.rows[0].attrs
        self.assertEqual(merged['inference'], 'COORDINATES: similar to AA sequence:RefSeq:NP_1.1,'
                                              'EXISTENCE: alignment:Splign:2.1.0')
        self.assertEqual(merged['gene_synonym'], 'A1,A2')
        self.assertEqual(merged['transl_except'], '(pos:4..6,aa:Sec),(pos:10..12,aa:Sec)')
        self.assertEqual({g: r['symbol'] for g, r in inventory(model).items()}, {'g': 'ABC', 'h': 'XYZ'})
        self.assertEqual(model.notices['CDS_with_nonstandard_translation_or_exception'], 1)
        # merged exceptions are preserved as text only: the transcript stays out of standard translation,
        # also after the normalized annotation is written and read back for protein extraction
        self.assertEqual(set(translation_gff(model, self.d / 'translation.gff3').values()), {'h'})
        write_normalized(model, self.d / 'normalized.gff3')
        again = load(self.d / 'normalized.gff3')
        self.assertEqual(again.index[model.rows[0].key].attrs['transl_except'], merged['transl_except'])
        self.assertEqual(set(translation_gff(again, self.d / 'translation.gff3').values()), {'h'})

    def test_identifiers_are_not_symbols(self):
        for name in ('ENSGALG00010011577', 'ENSG00000139618', 'ENSMUSG00000000001.5', 'ensgalt00010011577', 'LOC124418406'):
            self.assertFalse(valid_symbol(name), name)
        for name in ('ENSA', 'HOXC13', 'LINC01234', '2410002F23Rik'):
            self.assertTrue(valid_symbol(name), name)
        # accepted names that share a frame around a long number are reported, not removed
        names = [f'LINC{i:05d}' for i in range(30)] + [f'ZNF{i}' for i in range(300)] + ['MIR12136', 'HOXC13']
        self.assertEqual(identifier_like(names), {'LINC#': {'count': 30, 'examples': ['LINC00000', 'LINC00001', 'LINC00002']}})
        self.assertEqual(identifier_like(names, minimum=31), {})

    def test_gff3_attribute_keys(self):
        # PASA/TransDecoder models carry keys that start with a digit
        partial = 'ID=t1;Parent=g1;5_prime_partial=true;3_prime_partial=true'
        self.assertEqual(attrs(partial)[0]['3_prime_partial'], 'true')
        p = self.write(row('gene', 1, 90, 'ID=g1;Name=EVM%20prediction%20chr1.5') + row('mRNA', 1, 90, partial) +
                       row('CDS', 1, 90, 'ID=c1;Parent=t1', phase='0'))
        model = load(p, {'chr1': 200})
        write_normalized(model, self.d / 'normalized.gff3')
        self.assertEqual(load(self.d / 'normalized.gff3').index['t1'].attrs['5_prime_partial'], 'true')
        self.assertEqual(inventory(model)['g1']['symbol'], '')
        with self.assertRaisesRegex(AuditError, 'duplicate GFF3 attribute key: Note'):
            attrs('ID=t1;Note=a;Note=b')
        with self.assertRaisesRegex(AuditError, 'invalid GFF3 attribute key'):
            attrs('ID=t1;bad key=1')

    def test_symbol_equal_to_gene_id(self):
        # NCBI GTF: gene_id is the symbol and the gene attribute repeats it
        common = 'transcript_id "XM_1.1"; db_xref "GeneID:1"; gene "HYAL4";'
        p = self.write(row('CDS', 1, 90, 'gene_id "HYAL4"; ' + common, phase='0') +
                       row('exon', 1, 90, 'gene_id "HYAL4"; ' + common) +
                       row('CDS', 101, 190, 'gene_id "LOC770096"; transcript_id "XM_2.1"; gene "LOC770096";', phase='0') +
                       row('exon', 101, 190, 'gene_id "LOC770096"; transcript_id "XM_2.1"; gene "LOC770096";'), 'test.gtf')
        self.assertEqual({g: r['symbol'] for g, r in inventory(load(p, {'chr1': 200})).items()},
                         {'HYAL4': 'HYAL4', 'LOC770096': ''})
        # a GFF3 display Name that merely repeats the ID is still not a symbol
        p = self.write(row('gene', 1, 90, 'ID=gene0001;Name=gene0001') + row('mRNA', 1, 90, 'ID=t1;Parent=gene0001') +
                       row('CDS', 1, 90, 'ID=c1;Parent=t1', phase='0'))
        self.assertEqual(inventory(load(p, {'chr1': 200}))['gene0001']['symbol'], '')

    def test_gtf_repeated_identifiers_rejected(self):
        for key in ('gene_id', 'transcript_id', 'gene', 'gene_name', 'gene_biotype', 'protein_id', 'transl_table'):
            with self.assertRaisesRegex(AuditError, f'duplicate GTF attribute: {key} '):
                attrs(f'gene_id "g"; transcript_id "t"; {key} "x"; {key} "x";')

    def test_fasta_gzip_and_duplicate(self):
        p = self.d / 'x.fa.gz'
        with gzip.open(p, 'wt') as handle:
            handle.write('>chr1 description\nACGTN\n')
        self.assertEqual(genome_lengths(p), {'chr1': 5})
        p = self.write('>x\nACG\n>x\nTTT\n', 'x.fa')
        with self.assertRaisesRegex(AuditError, 'duplicate'):
            genome_lengths(p)

    def test_pair_ambiguity(self):
        for name in ('A.fa', 'A.fa.gz', 'A.gff'):
            self.write('x', name)
        with self.assertRaisesRegex(AuditError, 'ambiguous'):
            discover(self.d)

    def test_tree_ranks_and_duplicate_tip(self):
        p = self.write("((A:100,'B':0.1)99:1,(C:2,D:2):4);", 'tree.nwk')
        self.assertEqual(ranks(p, 'A'), {'A': 0, 'B': 1, 'C': 2, 'D': 2})
        p.write_text('((A,A),C);')
        with self.assertRaises(AuditError):
            ranks(p, 'A')

    def test_native_protection_and_preferred_override(self):
        native = {'symbol': 'OLD', 'symbol_candidates': ['OLD']}
        hits = [(1, 'NEAR', 'B', 'b', []), (2, 'FAR', 'C', 'c', []), (2, 'FAR', 'D', 'd', []), (2, 'FAR', 'E', 'e', [])]
        self.assertEqual(decide('g', native, hits, 123)[0], 'OLD')
        self.assertEqual(decide('g', native, hits, 123, 'C')[0], 'OLD')
        self.assertEqual(decide('g', native, hits, 123, override_native=True)[0], 'NEAR')
        self.assertEqual(decide('g', native, hits, 123, 'C', True)[0], 'FAR')
        self.assertTrue(decide('g', native, hits, 123, override_native=True)[1]['symbol_native_changed'])

    def test_tier_support_and_distant_ties(self):
        native = {'symbol': '', 'symbol_candidates': []}
        hits = [(1, 'A', 'B', 'b', []), (1, 'A', 'C', 'c', []),
                (1, 'B', 'D', 'd', []), (1, 'B', 'D', 'd2', []), (1, 'B', 'D', 'd3', [])]
        self.assertEqual(decide('g', native, hits, 123)[0], 'A')
        tied = [hits[0], hits[2], (2, 'B', 'E', 'e', []), (2, 'OTHER', 'F', 'f', [])]
        self.assertEqual(decide('g', native, tied, 123)[0], 'B')
        self.assertEqual(decide('g', native, tied, 123), decide('g', native, tied[::-1], 123))

    def test_unresolved_and_seeded_ties(self):
        native = {'symbol': '', 'symbol_candidates': []}
        hits = [(1, 'A', 'B', 'b', []), (1, 'B', 'C', 'c', [])]
        self.assertEqual(decide('g', native, hits, 123)[0], '')
        self.assertEqual(decide('g', native, hits, 123, tie_policy='seeded'),
                         decide('g', native, hits[::-1], 123, tie_policy='seeded'))
        old = {'symbol': 'OLD', 'symbol_candidates': ['OLD']}
        self.assertEqual(decide('g', old, hits, 123, override_native=True)[0], 'OLD')
        conflict = {'symbol': '', 'symbol_candidates': ['OLD', 'OTHER']}
        self.assertEqual(decide('g', conflict, hits[:1], 123)[0], '')
        self.assertEqual(decide('g', conflict, hits[:1], 123, override_native=True)[0], 'A')

    def test_native_retains_bare_label(self):
        order = ['a', 'b', 'c']
        mapping = {g: 'GENE_'+g for g in order}
        decisions = {g: ('ABC', {}) for g in order}
        genes = {g: {'symbol': 'ABC' if g == 'b' else '', 'is_lnc': False} for g in order}
        self.assertEqual(labels_for(order, mapping, decisions, genes),
                         {'a': 'ABC-L1', 'b': 'ABC', 'c': 'ABC-L2'})
        genes['c']['symbol'] = 'ABC'
        self.assertEqual(set(labels_for(order, mapping, decisions, genes).values()),
                         {'ABC-L1', 'ABC-L2', 'ABC-L3'})

    def test_overlap_is_exonic_and_stranded(self):
        text = row('gene', 1, 1000, 'ID=g') + row('mRNA', 1, 1000, 'ID=t;Parent=g')
        text += row('exon', 1, 90, 'Parent=t') + row('CDS', 1, 90, 'Parent=t', phase='0')
        index = OverlapIndex(load(self.write(text)))
        self.assertEqual(index.overlap('chr1', '+', [(300, 390)]), {})
        self.assertEqual(index.overlap('chr1', '-', [(1, 90)]), {})
        self.assertEqual(index.overlap('chr1', '+', [(1, 90)]), {'g': 1})

    def test_miniprot_partial_disruption_and_overlap(self):
        index = OverlapIndex(load(self.write(gene())))
        text = row('mRNA', 1, 90, 'ID=h1;Target=q1 1 30;Identity=0.9')
        text += row('CDS', 1, 90, 'Parent=h1', phase='0')
        text += row('mRNA', 301, 390, 'ID=h2;Target=q2 1 30;Identity=0.9;Frameshift=1')
        text += row('CDS', 301, 390, 'Parent=h2', phase='0')
        args = SimpleNamespace(min_cov=.7, min_identity=.3, min_overlap=.5)
        hit = parse_hits(self.write(text, 'hits.gff'), {'q1': 30, 'q2': 30}, index, args)
        self.assertEqual(hit['q1'][0]['status'], 'annotated_unlinked')
        self.assertEqual(hit['q2'][0]['status'], 'disrupted_hit')

    def test_unknown_strand_overlap_requires_review(self):
        text = row('gene', 1, 90, 'ID=g', strand='.') + row('transcript', 1, 90, 'ID=t;Parent=g', strand='.')
        text += row('exon', 1, 90, 'Parent=t', strand='.')
        index = OverlapIndex(load(self.write(text)))
        text = row('mRNA', 1, 90, 'ID=h;Target=q 1 30;Identity=0.9') + row('CDS', 1, 90, 'Parent=h', phase='0')
        args = SimpleNamespace(min_cov=.7, min_identity=.3, min_overlap=.5)
        hit = parse_hits(self.write(text, 'hits.gff'), {'q': 30}, index, args)
        self.assertEqual(hit['q'][0]['status'], 'overlap_review')

    def test_completed_empty_stage_and_corrupt_cache(self):
        calls = []
        def build(p):
            calls.append(1)
            (p / 'empty.tsv').write_text('')
        p = self.d / 'stage'
        stage(p, {'x': 1}, build)
        stage(p, {'x': 1}, build)
        self.assertEqual(len(calls), 1)
        (p / 'empty.tsv').write_text('corrupt')
        stage(p, {'x': 1}, build)
        self.assertEqual(len(calls), 2)

    def test_failed_stage_preserves_previous(self):
        p = self.d / 'stage'
        stage(p, 1, lambda t: (t / 'x').write_text('old'))
        def fail(t):
            (t / 'x').write_text('new')
            raise AuditError('failed')
        with self.assertRaises(AuditError):
            stage(p, 2, fail)
        self.assertEqual((p / 'x').read_text(), 'old')

    def test_compact_orthofinder_and_empty_pairwise(self):
        root = self.d / 'Results_test'
        (root / 'Species_Tree').mkdir(parents=True)
        (root / 'Species_Tree' / 'SpeciesTree_rooted.txt').write_text('((A,B),C);')
        (root / 'Orthologues').mkdir()
        for ds in ('A', 'B', 'C'):
            with gzip.open(root / 'Orthologues' / (ds + '.tsv.gz'), 'wt') as h:
                h.write(f'Orthogroup\t{ds}\tSpecies\tOrthologs\n')
                if ds == 'A':
                    h.write('OG1\tg0001\tB\tg0001\n')
        maps = {d: {'g0001': d.lower()} for d in ('A', 'B', 'C')}
        _, pairs, _, _ = read_results(root, maps)
        self.assertEqual(pairs, {(('A', 'a'), ('B', 'b'))})


if __name__ == '__main__':
    unittest.main()
