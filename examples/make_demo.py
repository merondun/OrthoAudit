#!/usr/bin/env python3
"""Generate four tiny synthetic genomes with known annotation gaps (not real taxa)."""
import argparse
import random
from pathlib import Path

CODONS = dict(zip('ACDEFGHIKLMNPQRSTVWY',
    ['GCT','TGT','GAT','GAA','TTT','GGT','CAT','ATT','AAA','CTG','ATG','AAT','CCT','CAA','CGT','TCT','ACT','GTT','TGG','TAT']))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--outdir', type=Path, default=Path('demo_inputs'))
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(1234)
    ancestral = ['M' + ''.join(rng.choice(list(CODONS)) for _ in range(299)) for _ in range(24)]
    for species, divergence in [('A', 0), ('B', .03), ('C', .10), ('D', .12)]:
        seqs, annotations = [], ['##gff-version 3\n']
        position = 1
        for number, protein in enumerate(ancestral, 1):
            sequence = ''.join(rng.choice(list(CODONS)) if rng.random() < divergence else x for x in protein)
            dna = ''.join(CODONS[x] for x in sequence) + 'TAA'
            end = position + len(dna) - 1
            gid, tid, symbol = f'{species}.gene{number:03d}', f'{species}.tx{number:03d}', f'DEMO{number:03d}'
            if species == 'A' and number == 1:
                symbol = 'OLD_NAME'
            if not (species == 'A' and number in (4, 5)):
                for kind, phase, attrs in [('gene', '.', f'ID={gid};gene_symbol={symbol}'),
                    ('mRNA', '.', f'ID={tid};Parent={gid}'), ('exon', '.', f'Parent={tid}'), ('CDS', '0', f'Parent={tid}')]:
                    annotations.append(f'chr1\tdemo\t{kind}\t{position}\t{end}\t.\t+\t{phase}\t{attrs}\n')
            if species == 'A' and number == 5:
                dna = 'N'*len(dna)
            seqs.append(dna + 'N'*500)
            position = end + 501
        (args.outdir / (species + '.fa')).write_text('>chr1\n' + '\n'.join(seqs) + '\n')
        (args.outdir / (species + '.gff3')).write_text(''.join(annotations))
    print(f'created {args.outdir}: A lacks annotation for DEMO004; A lacks sequence for DEMO005; DEMO001 is named OLD_NAME in A')


if __name__ == '__main__':
    main()
