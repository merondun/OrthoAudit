#!/usr/bin/env python3
"""Deterministic external-tool fixtures; these are not biological benchmarks."""
import gzip
import itertools
import json
import os
import sys
import zipfile
from pathlib import Path

name, args = Path(sys.argv[0]).name, sys.argv[1:]
if args in (['--version'], ['-h'], ['version']):
    print(name + ' fixture-1.0')
    raise SystemExit(0)
with open(os.environ['FAKE_CALLS'], 'a') as handle:
    handle.write(json.dumps([name] + args) + '\n')
if os.environ.get('FAIL_TOOL') == name:
    print('intentional tool failure', file=sys.stderr)
    raise SystemExit(9)


def value(flag):
    return args[args.index(flag)+1]


def fasta(path):
    records, key = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            records[key] = ''
        else:
            records[key] += line
    return records


if name == 'gffread':
    txs = [line.split('\t')[8].split('ID=')[1].split(';')[0] for line in Path(args[0]).read_text().splitlines()
           if not line.startswith('#') and line.split('\t')[2] == 'mRNA']
    with open(value('-y'), 'w') as handle:
        for i, tx in enumerate(txs):
            handle.write(f'>{tx}\nM' + 'AKN'[i % 3]*29 + '\n')
elif name == 'orthofinder':
    resumed = '-b' in args
    if resumed:
        # like OrthoFinder -b: reuse the completed search, write results beneath the working directory
        work = Path(value('-b'))
        root = work / 'OrthoFinder' / 'Results_fixture'
        species = [line.split(': ') for line in (work / 'SpeciesIDs.txt').read_text().splitlines()]
        proteins = {name[:-3]: fasta(work / f'Species{i}.fa') for i, name in species}
    else:
        root = Path(value('-o')) / 'Results_fixture'
        work = root / 'WorkingDirectory'
        work.mkdir(parents=True)
        proteins = {p.stem: fasta(p) for p in sorted(Path(value('-f')).glob('*.fa'))}
        (work / 'SpeciesIDs.txt').write_text(''.join(f'{i}: {ds}.fa\n' for i, ds in enumerate(proteins)))
        for i, ds in enumerate(proteins):
            (work / f'Species{i}.fa').write_text(''.join(f'>{k}\n{v}\n' for k, v in proteins[ds].items()))
            for j in range(len(proteins)):
                with gzip.open(work / f'Blast{i}_{j}.txt.gz', 'wt') as handle:
                    handle.write('')
        (work / 'clusters_OrthoFinder_I1.5.txt_id_pairs.txt').write_text('fixture')
        (work / 'large-intermediate.txt').write_text('fixture')
    # FastME 2.1 truncates input file names beyond 256 characters; species-tree inference then fails
    matrix = root / 'WorkingDirectory' / 'Distances_SpeciesTree' / 'OG0000000_tree_id.txt.dist.phylip'
    if len(str(matrix)) > 256 or (os.environ.get('FAIL_ORTHOFINDER_TREES') and not resumed):
        print(f"Error: Cannot open file '{matrix.name[:-1]}'", file=sys.stderr)
        raise SystemExit(1)
    (root / 'Species_Tree').mkdir(parents=True)
    (root / 'Species_Tree' / 'SpeciesTree_rooted.txt').write_text('((A,B),C);\n')
    for a, b in itertools.combinations(sorted(proteins), 2):
        folder = root / 'Orthologues' / ('Orthologues_' + a)
        folder.mkdir(parents=True, exist_ok=True)
        with open(folder / f'{a}__v__{b}.tsv', 'w') as handle:
            handle.write(f'Orthogroup\t{a}\t{b}\nOG1\tg00000001\tg00000001\n')
            if a == 'B' and b == 'C':
                handle.write('OG2\tg00000002\tg00000002\nOG3\tg00000003\tg00000003\n')
elif name == 'miniprot':
    if '-d' in args:
        Path(value('-d')).write_text('index fixture')
    else:
        print('##gff-version 3')
        for i, (key, sequence) in enumerate(fasta(args[-1]).items(), 1):
            if 'K' not in sequence:
                continue
            print(f'chr1\tminiprot\tmRNA\t401\t490\t90\t+\t.\tID=h{i};Target={key} 1 30;Identity=0.9')
            print(f'chr1\tminiprot\tCDS\t401\t490\t90\t+\t0\tParent=h{i}')
elif name == 'datasets':
    accession = args[3]
    with zipfile.ZipFile(value('--filename'), 'w') as archive:
        archive.writestr(f'ncbi_dataset/data/{accession}/{accession}_genomic.fna', '>chr1\n' + 'ATG'*100 + '\n')
        archive.writestr(f'ncbi_dataset/data/{accession}/genomic.gff', '##gff-version 3\n')
        archive.writestr('ncbi_dataset/data/assembly_data_report.jsonl', json.dumps({'accession': accession}))
else:
    print(name + ' fixture')
