"""The two public commands."""
import argparse
import re
import sys
from pathlib import Path

from . import __version__
from .common import MARKER_FRACTION, AuditError, marker_fraction, say


def positive(text):
    number = int(text)
    if number < 1:
        raise argparse.ArgumentTypeError('must be >= 1')
    return number


def fraction(text):
    number = float(text)
    if not 0 <= number <= 1:
        raise argparse.ArgumentTypeError('must be between 0 and 1')
    return number


def parser():
    ap = argparse.ArgumentParser(prog='orthoaudit', description='Audit genome annotation coverage and assign provisional gene symbols.')
    ap.add_argument('--version', action='version', version=f'orthoaudit {__version__}')
    sub = ap.add_subparsers(dest='command', required=True)
    scan = sub.add_parser('scan', help='validate inputs, infer orthology, audit missing symbols')
    scan.add_argument('--inputs', type=Path, help='directory of matched prefix.fa/fna/fasta + prefix.gff/gff3/gtf pairs; gzip accepted')
    scan.add_argument('--manifest', type=Path, help='optional TSV: sample, genome, annotation (for non-matching filenames)')
    scan.add_argument('--accessions', nargs='+', default=[], metavar='GCF_ACCESSION', help='versioned NCBI assembly accessions; supplement local inputs')
    scan.add_argument('--outdir', '-o', type=Path, required=True)
    scan.add_argument('--threads', '-t', type=positive, default=8)
    scan.add_argument('--preflight-only', action='store_true', help='validate/normalize all inputs and check tools without running analyses')
    scan.add_argument('--orthofinder-results', type=Path, help='import one existing Results directory using original gene IDs; never deletes it')
    scan.add_argument('--keep-work', action='store_true', help='retain raw OrthoFinder and miniprot files; default keeps only compact evidence')
    scan.add_argument('--rescue-scope', choices=['universal', 'all'], default='all', help='which absent symbols to search for in each genome. all (default): carried by any other annotation. universal: only those carried by every other annotation that has symbols; faster')
    scan.add_argument('--no-rescue', action='store_true', help='omit miniprot; report unresolved cases as not_searched')
    scan.add_argument('--min-cov', type=fraction, default=.70)
    scan.add_argument('--min-identity', '--min-id', type=fraction, default=.30)
    scan.add_argument('--min-overlap', type=fraction, default=.50, help='same-strand exon/CDS overlap fraction of aligned coding bases [0.5]')
    scan.add_argument('--max-intron', type=positive, default=500000)
    scan.add_argument('--max-hits', type=positive, default=5)
    scan.add_argument('--max-missing-protein-fraction', type=fraction, default=.05)
    scan.add_argument('--exclude-symbol-regex', default='', help='additional regex identifying custom placeholder names')
    scan.add_argument('--figure-height', type=float, help='plot height in inches; otherwise scales with sample count')
    scan.add_argument('--marker-fraction', type=marker_fraction, default=MARKER_FRACTION,
                      help='share of the other assemblies that must hold an orthogroup exactly once for it to count as a completeness marker [0.9]')
    scan.add_argument('--exclude-organelles', action='store_true', help='Exclude annotated organellar sequences before genome auditing')
    assign = sub.add_parser('assign', help='name and renumber one sample from a completed scan')
    assign.add_argument('--scan', type=Path, default=Path('.'), help='completed scan directory [current directory]')
    assign.add_argument('--sample', required=True, help='sample prefix from scan')
    assign.add_argument('--out-prefix', '--out_prefix', required=True, type=Path)
    assign.add_argument('--id-prefix', '--id_prefix', default='GENE_')
    assign.add_argument('--preferred-reference', default='', help='use this reference whenever it has a named ortholog, regardless of tree rank')
    assign.add_argument('--override-native', action='store_true', help='permit replacing existing native symbols using orthology evidence')
    assign.add_argument('--tie-policy', choices=['unresolved', 'seeded'], default='unresolved', help='leave residual ties unresolved, or explicitly allow seeded provisional selection')
    assign.add_argument('--seed', type=int, default=123, help='random seed for --tie-policy seeded [123]')
    assign.add_argument('--exclude-symbol-regex', default='', help='regex of names to treat as placeholders: not kept as existing names and not transferred')
    assign.add_argument('--require-exons', action='store_true', help='fail before publishing if any transcript lacks exons (e.g. PIPseeker input)')
    assign.add_argument('--overwrite', action='store_true', help='replace existing assignment outputs after all validation succeeds')
    clade = sub.add_parser('clade', help='from a completed scan: the status in one sample of every symbol shared by the annotations below a species-tree node')
    clade.add_argument('--scan', type=Path, default=Path('.'), help='completed scan directory [current directory]')
    clade.add_argument('--target', required=True, help='sample whose status is reported; it never defines the shared set')
    clade.add_argument('--between', nargs=2, required=True, metavar='SAMPLE',
                       help='two samples; the clade is everything below their most recent common ancestor on the scan tree')
    clade.add_argument('--exclude', nargs='*', default=[], metavar='SAMPLE', help='samples below the node that should not define the shared set, e.g. custom annotations')
    clade.add_argument('--out-prefix', '--out_prefix', type=Path, required=True)
    clade.add_argument('--exclude-symbol-regex', default='', help='regex of names to treat as placeholders')
    clade.add_argument('--overwrite', action='store_true', help='replace existing outputs')
    return ap


def main(argv=None):
    ap = parser()
    args = ap.parse_args(argv)
    try:
        if args.command == 'scan':
            if not (args.inputs or args.manifest or args.accessions):
                ap.error('scan requires --inputs, --manifest or --accessions')
            if args.figure_height is not None and not 0 < args.figure_height < float('inf'):
                ap.error('--figure-height must be positive and finite')
            if args.min_overlap == 0:
                ap.error('--min-overlap must be > 0')
            re.compile(args.exclude_symbol_regex)
            from .pipeline import scan
            scan(args)
        elif args.command == 'assign':
            if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', args.id_prefix):
                ap.error('--id-prefix must start with a letter and contain only letters, digits and underscores')
            re.compile(args.exclude_symbol_regex)
            from .assign import assign
            assign(args)
        elif args.command == 'clade':
            re.compile(args.exclude_symbol_regex)
            from .report import clade_symbols
            clade_symbols(args.scan, args.target, args.between, args.out_prefix, args.exclude, args.exclude_symbol_regex, args.overwrite)
    except KeyboardInterrupt:
        say('interrupted; verified completed stages will be reused on the next run')
        sys.exit(130)
    except (AuditError, OSError, ValueError, KeyError, RecursionError, re.error) as exc:
        say(f'error: {exc}')
        sys.exit(1)
