"""Normalize OrthoFinder's pairwise and compact ortholog output formats."""
import csv
import gzip
import shutil
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

from .common import AuditError, command, digest, json_read, json_write, op, say, signature, stage, table
from .phylogeny import ranks

# FastME 2.1 silently truncates input file names beyond 256 characters, so species-tree inference
# fails under deep output directories; the margin also covers its *_fastme_stat.txt companion file
FASTME_PATH_LIMIT = 240
# deepest file OrthoFinder hands FastME beneath its output directory: new run, resumed (-b) run
DEEPEST = ('/Results_Mmm00_00/WorkingDirectory/Distances_SpeciesTree/OG0000000_tree_id.txt.dist.phylip',
           '/Results_Mmm00_00/WorkingDirectory/OrthoFinder/Results_Mmm00_00/WorkingDirectory'
           '/Distances_SpeciesTree/OG0000000_tree_id.txt.dist.phylip')
RETAINED = 'orthoaudit_failed.json'


@contextmanager
def short_path(folder, resumed=False):
    """Yield folder, or a short symlink to it when OrthoFinder's paths would exceed FastME's limit."""
    def fits(path):
        return len(str(path / 'raw')) + len(DEEPEST[resumed]) <= FASTME_PATH_LIMIT

    if fits(folder):
        yield folder
        return
    # the data stay in the output directory; only OrthoFinder's view of the path is shortened
    holder = None
    for base in dict.fromkeys((tempfile.gettempdir(), '/tmp')):
        try:
            candidate = Path(tempfile.mkdtemp(prefix='oa-', dir=base))
        except OSError:
            continue
        try:
            (candidate / 'w').symlink_to(folder, target_is_directory=True)
            if fits(candidate / 'w'):
                holder = candidate
                break
        except OSError:
            pass
        shutil.rmtree(candidate, ignore_errors=True)
    if holder is None:
        raise AuditError(f'OrthoFinder working path is too long for FastME (file names beyond 256 characters '
                         f'are truncated): {folder}; set TMPDIR to a short writable directory or use a shorter --outdir')
    say(f'long output path: running OrthoFinder through the short alias {holder / "w"}')
    try:
        yield holder / 'w'
    finally:
        (holder / 'w').unlink(missing_ok=True)
        shutil.rmtree(holder, ignore_errors=True)


def search_directory(raw):
    """Return the WorkingDirectory of a raw run whose all-vs-all search finished, else None."""
    found = sorted(Path(raw).glob('Results_*/WorkingDirectory'))
    if len(found) != 1:
        return None
    wd = found[0]
    try:
        species = [int(line.split(':', 1)[0]) for line in (wd / 'SpeciesIDs.txt').read_text().splitlines()
                   if line.strip() and not line.startswith('#')]
    except (OSError, ValueError):
        return None
    # OrthoFinder writes clusters only after reading every pairwise search result
    if not species or not list(wd.glob('clusters_OrthoFinder_*_id_pairs.txt')):
        return None
    if any(not (wd / f'Blast{i}_{j}.txt.gz').is_file() for i in species for j in species):
        return None
    return wd


def retain(source, failed, key):
    """Keep a failed run for the next scan when its expensive sequence search can be reused."""
    try:
        if search_directory(source) is None:
            return
        if failed.exists():
            shutil.rmtree(failed)
        source.replace(failed)
        json_write(failed / RETAINED, {'key': key})
        say(f'retained OrthoFinder results with a completed sequence search: {failed}; the next scan with '
            'unchanged inputs resumes from them (delete that directory to force a new search)')
    except OSError as exc:
        say(f'WARNING: could not retain failed OrthoFinder results: {exc}')


def adopt(failed, key, source):
    """Move a retained run back into the stage; return its WorkingDirectory if it can be resumed."""
    if not failed.exists():
        return None
    try:
        receipt = json_read(failed / RETAINED)
    except (OSError, ValueError):
        raise AuditError(f'refusing to replace an unrecognized directory: {failed}; move it aside') from None
    if not isinstance(receipt, dict) or receipt.get('key') != key or search_directory(failed) is None:
        shutil.rmtree(failed)
        say('discarded retained OrthoFinder results: inputs or tools changed since that run')
        return None
    failed.replace(source)
    (source / RETAINED).unlink()
    wd = search_directory(source)
    # remove the output of an earlier resume attempt so exactly one result set exists afterwards
    shutil.rmtree(wd / 'OrthoFinder', ignore_errors=True)
    return wd


def locate(root):
    root = Path(root)
    trees = sorted(root.rglob('Species_Tree/SpeciesTree_rooted.txt'))
    if len(trees) != 1:
        raise AuditError(f'expected exactly one OrthoFinder rooted tree beneath {root}; found {len(trees)}')
    return trees[0].parent.parent, trees[0]


def read_results(root, maps, external=False):
    root, tree = locate(root)
    datasets = set(maps)
    if set(ranks(tree, sorted(datasets)[0])) != datasets:
        raise AuditError('OrthoFinder tree tips do not match current sample IDs')
    tables = sorted(root.glob('Ortholog*/Ortholog*_*/*__v__*.tsv'))
    compact = sorted(root.glob('Ortholog*/*.tsv.gz'))
    if not tables and not compact:
        raise AuditError(f'no supported ortholog tables found in {root}')
    pairs, covered = set(), set()
    originals = {d: set(m.values()) for d, m in maps.items()}

    def ids(ds, text):
        if ds not in datasets:
            raise AuditError(f'unknown ortholog dataset: {ds}')
        result = []
        for value in text.split(','):
            value = value.strip()
            if not value:
                continue
            if external:
                if value not in originals[ds]:
                    raise AuditError(f'external OrthoFinder ID absent from current proteome: {ds}/{value}')
                result.append(value)
            else:
                if value not in maps[ds]:
                    raise AuditError(f'unknown OrthoFinder gene: {ds}/{value}')
                result.append(maps[ds][value])
        return result

    def link(a, xs, b, ys):
        if a == b:
            raise AuditError('ortholog table unexpectedly links a sample to itself')
        left, right = ids(a, xs), ids(b, ys)
        covered.update((a, b))
        for x in left:
            for y in right:
                pairs.add(tuple(sorted(((a, x), (b, y)))))

    for path in tables:
        with op(path) as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            columns = reader.fieldnames or []
            refs = [c for c in columns if c in datasets]
            if len(refs) != 2 or len(columns) != len(set(columns)):
                raise AuditError(f'unrecognized pairwise ortholog header: {path}')
            a, b = refs
            covered.update(refs)
            for row in reader:
                if None in row or any(v is None for v in row.values()):
                    raise AuditError(f'malformed ortholog row: {path}')
                link(a, row[a], b, row[b])
    for path in compact:
        a = path.name[:-7]
        with op(path) as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {a, 'Species', 'Orthologs'} <= set(reader.fieldnames or []):
                raise AuditError(f'unrecognized compact ortholog header: {path}')
            if a not in datasets:
                raise AuditError(f'unknown compact ortholog dataset: {a}')
            covered.add(a)
            for row in reader:
                link(a, row[a], row['Species'], row['Orthologs'])
    if covered != datasets:
        raise AuditError(f'ortholog tables missing datasets: {sorted(datasets-covered)}')
    groups = {}
    paths = [root / 'Phylogenetic_Hierarchical_Orthogroups' / 'N0.tsv', root / 'Orthogroups' / 'Orthogroups.tsv']
    source = next((p for p in paths if p.is_file()), None)
    if source:
        with open(source) as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not datasets <= set(reader.fieldnames or []):
                raise AuditError('orthogroup columns do not match samples')
            for row in reader:
                group = row.get('HOG') or row.get('Orthogroup')
                if not group:
                    raise AuditError('orthogroup table lacks HOG/Orthogroup identifiers')
                for ds in datasets:
                    for gid in ids(ds, row[ds]):
                        if (ds, gid) in groups and groups[ds, gid] != group:
                            raise AuditError(f'{ds}/{gid} occurs in multiple orthogroups')
                        groups[ds, gid] = group
    return tree, pairs, groups, root


def build_orthology(out, prep, proteins, args, versions):
    maps = {ds: json_read(p / 'ids.json') for ds, p in proteins.items()}
    external = args.orthofinder_results.resolve() if args.orthofinder_results else None
    dependencies = {'proteins': {d: digest(p / 'proteins.fa') for d, p in proteins.items()},
                    'maps': maps, 'orthofinder': versions.get('orthofinder')}
    if external:
        dependencies['external'] = {str(p): digest(p) for p in sorted(external.rglob('*'))
                                    if p.is_file() and (p.name.endswith(('.tsv', '.tsv.gz')) or p.name == 'SpeciesTree_rooted.txt')}

    failed = out / 'work' / 'orthofinder_failed'
    run_key = signature({'proteins': dependencies['proteins'],
                         'tools': {n: versions.get(n) for n in ('orthofinder', 'diamond', 'mcl', 'fastme')}})

    def build(temp):
        if external:
            source = external
            say('importing external OrthoFinder results: original gene IDs must match current inputs')
            tree, pairs, groups, root = read_results(source, maps, True)
        else:
            source = temp / 'raw'
            proteomes = temp / 'proteomes'
            log = out / 'logs' / 'orthofinder.log'
            threads = ['-t', args.threads, '-a', max(1, args.threads // 4)]
            resume = adopt(failed, run_key, source)
            try:
                with short_path(temp, resume is not None) as base:
                    if resume:
                        say('resuming retained OrthoFinder run from its completed sequence search')
                        command(['orthofinder', '-b', base / resume.relative_to(temp)] + threads, log)
                    else:
                        proteomes.mkdir()
                        for ds, p in proteins.items():
                            shutil.copyfile(p / 'proteins.fa', proteomes / (ds + '.fa'))
                        command(['orthofinder', '-f', base / 'proteomes', '-o', base / 'raw'] + threads
                                + ['-S', 'diamond'], log)
                tree, pairs, groups, root = read_results(resume / 'OrthoFinder' if resume else source, maps)
            except BaseException:
                retain(source, failed, run_key)
                raise
        shutil.copyfile(tree, temp / 'SpeciesTree_rooted.txt')
        with gzip.open(temp / 'orthologs.tsv.gz', 'wt', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample', 'gene_id', 'reference', 'reference_gene_id'])
            for (a, x), (b, y) in sorted(pairs):
                writer.writerow([a, x, b, y])
        with gzip.open(temp / 'orthogroups.tsv.gz', 'wt', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample', 'gene_id', 'orthogroup'])
            writer.writerows([d, g, og] for (d, g), og in sorted(groups.items()))
        json_write(temp / 'provenance.json', {'source': str(root), 'external': bool(external),
                                              'ortholog_pairs': len(pairs), 'dependencies': dependencies})
        if not external:
            shutil.rmtree(proteomes, ignore_errors=True)
            if args.keep_work:
                # large raw files are deliberately outside the checksummed compact stage
                keep = out / 'work' / 'orthofinder_raw'
                if keep.exists():
                    raise AuditError(f'{keep} already exists; use a fresh outdir to keep another raw run')
                source.replace(keep)
            else:
                shutil.rmtree(source)
                say('removed raw OrthoFinder results after validating compact tree and ortholog tables')
    return stage(out / 'work' / 'orthology', dependencies, build)


def load_compact(path):
    from .common import read_table
    pairs, groups = defaultdict(set), {}
    for r in read_table(path / 'orthologs.tsv.gz'):
        a, x, b, y = (r[k] for k in ('sample', 'gene_id', 'reference', 'reference_gene_id'))
        pairs[a, x].add((b, y))
        pairs[b, y].add((a, x))
    for r in read_table(path / 'orthogroups.tsv.gz'):
        groups[r['sample'], r['gene_id']] = r['orthogroup']
    return pairs, groups
