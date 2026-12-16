"""Local pairing and versioned NCBI assembly downloads."""
import gzip
import re
import shutil
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

from .common import AuditError, command, digest, json_write, lock, say

ACCESSION = re.compile(r'GC[AF]_\d{9}\.\d+')


def discover(folder, allow_unpaired=False):
    ann, genomes = {}, {}
    if not folder.is_dir():
        raise AuditError(f'input directory does not exist: {folder}')
    for path in sorted(folder.iterdir()):
        if not path.is_file():
            continue
        match = re.fullmatch(r'(.+)\.(gff3?|gtf|fa|fna|fasta)(\.gz)?', path.name, re.I)
        if not match:
            continue
        name, ext, _ = match.groups()
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name):
            raise AuditError(f'dataset prefix must use letters/digits/._- only: {name!r}')
        dest = ann if ext.lower() in {'gff', 'gff3', 'gtf'} else genomes
        if name in dest:
            raise AuditError(f'ambiguous duplicate inputs for {name}: {dest[name].name}, {path.name}; keep one')
        dest[name] = path.resolve()
    if not allow_unpaired and ann.keys() != genomes.keys():
        raise AuditError(f'unpaired input prefixes; annotation only={sorted(ann.keys()-genomes.keys())}; '
                         f'genome only={sorted(genomes.keys()-ann.keys())}. Use exact matching prefixes or --manifest.')
    return {name: {'annotation': ann[name], 'genome': genomes[name]} for name in sorted(ann.keys() & genomes.keys())}, ann, genomes


def load_manifest(path):
    from .common import read_table
    datasets = {}
    for row in read_table(path):
        if not {'sample', 'genome', 'annotation'} <= row.keys():
            raise AuditError('manifest requires sample, genome, annotation columns')
        name = row['sample']
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name) or name in datasets:
            raise AuditError(f'invalid or duplicate sample in manifest: {name}')
        entry = {}
        for key in ('genome', 'annotation'):
            p = Path(row[key]).expanduser()
            p = p if p.is_absolute() else path.parent / p
            if not p.is_file():
                raise AuditError(f'manifest {name}: missing {key}: {p}')
            entry[key] = p.resolve()
        datasets[name] = entry
    return datasets


def download(accession, folder, log):
    if not ACCESSION.fullmatch(accession):
        raise AuditError(f'use a versioned assembly accession, e.g. GCF_036370855.1: {accession}')
    folder.mkdir(parents=True, exist_ok=True)
    with lock(folder):
        paired, ann, genomes = discover(folder, allow_unpaired=True)
        matching = [k for k in set(ann) | set(genomes) if k == accession or k.startswith(accession + '_')]
        if len(matching) > 1:
            raise AuditError(f'multiple local prefixes match {accession}: {matching}; use a manifest')
        name = matching[0] if matching else accession
        if name in paired:
            say(f'{accession}: using existing pair {name}')
            return
        if name in ann or name in genomes:
            raise AuditError(f'{accession}: incomplete existing pair {name}; complete/remove that partial pair before downloading '
                             '(will not combine an unknown custom file with a downloaded counterpart)')
        if not shutil.which('datasets'):
            raise AuditError('NCBI download requested but datasets is missing; install ncbi-datasets-cli')
        with tempfile.TemporaryDirectory(prefix='.download-', dir=folder) as temp:
            temp = Path(temp)
            archive = temp / 'ncbi.zip'
            command(['datasets', 'download', 'genome', 'accession', accession, '--include', 'genome,gff3',
                     '--filename', archive, '--no-progressbar'], log)
            with zipfile.ZipFile(archive) as z:
                prefix = f'ncbi_dataset/data/{accession}/'
                fa = [n for n in z.namelist() if n.startswith(prefix) and n.endswith('.fna')]
                gff = [n for n in z.namelist() if n.startswith(prefix) and n.endswith('.gff')]
                if len(fa) != 1 or len(gff) != 1:
                    raise AuditError(f'{accession}: NCBI package lacks exactly one genome and annotated GFF; '
                                     f'found {len(fa)} FASTA, {len(gff)} GFF. Assembly may be unannotated.')
                for member, suffix in ((fa[0], '.fa.gz'), (gff[0], '.gff.gz')):
                    parts = PurePosixPath(member).parts
                    if '..' in parts or member.startswith('/') or z.getinfo(member).file_size == 0:
                        raise AuditError(f'invalid NCBI archive member: {member}')
                    with z.open(member) as src, gzip.open(temp / (accession + suffix), 'wb') as dst:
                        shutil.copyfileobj(src, dst, 1 << 20)
                metadata = {'accession': accession, 'files': {s: digest(temp / (accession + s))
                            for s in ('.fa.gz', '.gff.gz')}, 'source': 'NCBI Datasets',
                            'note': 'assembly version is pinned; NCBI annotation releases may change'}
                report = 'ncbi_dataset/data/assembly_data_report.jsonl'
                if report in z.namelist():
                    metadata['assembly_data_report'] = z.read(report).decode()
            made = []
            try:
                for suffix in ('.fa.gz', '.gff.gz'):
                    dest = folder / (accession + suffix)
                    if dest.exists():
                        raise AuditError(f'refusing to overwrite input: {dest}')
                    (temp / dest.name).replace(dest)
                    made.append(dest)
                json_write(folder / (accession + '.download.json'), metadata)
            except BaseException:
                for p in made:
                    p.unlink(missing_ok=True)
                raise
        say(f'{accession}: downloaded genome + annotation')


def resolve(args, out):
    folder = args.inputs.resolve() if args.inputs else out / 'inputs'
    if args.accessions:
        for accession in dict.fromkeys(args.accessions):
            download(accession, folder, out / 'logs' / 'downloads.log')
    datasets = discover(folder)[0] if args.inputs or args.accessions else {}
    if args.manifest:
        for name, entry in load_manifest(args.manifest.resolve()).items():
            if name in datasets and datasets[name] != entry:
                raise AuditError(f'manifest conflicts with discovered sample {name}')
            datasets[name] = entry
    if len(datasets) < 3:
        raise AuditError('scan requires at least three genome/annotation pairs to infer a useful rooted species tree')
    return dict(sorted(datasets.items()))
