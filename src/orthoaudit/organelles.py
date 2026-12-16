"""Optional nuclear-only inputs for OrthoAudit; original files remain untouched."""
import gzip
from pathlib import Path

from .common import AuditError, digest, json_write, op, say, stage

ORGANELLES = {'mitochondrion', 'chloroplast', 'plastid', 'apicoplast', 'kinetoplast', 'chromoplast', 'leucoplast', 'proplastid'}


def organellar_seqids(annotation):
    excluded = {}
    with op(annotation) as handle:
        for line in handle:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9 or fields[2] != 'region':
                continue
            for attribute in fields[8].split(';'):
                key, sep, value = attribute.partition('=')
                if sep and key.strip() == 'genome' and value.strip().casefold() in ORGANELLES:
                    excluded[fields[0]] = value.strip().casefold()
    return excluded


def filter_inputs(data, out):
    filtered = {}
    for sample, entry in data.items():
        excluded = organellar_seqids(entry['annotation'])
        if not excluded:
            filtered[sample] = entry
            say(f'{sample}: no explicitly labelled organellar contigs detected')
            continue
        deps = {'inputs': {k: {'path': str(p), 'sha256': digest(p)} for k, p in entry.items()},
                'excluded': excluded, 'filter_code_sha256': digest(Path(__file__))}

        def build(temp):
            kept = 0
            with op(entry['annotation']) as src, gzip.open(temp / f'{sample}.gff.gz', 'wt', compresslevel=1) as dst:
                for line in src:
                    if line.startswith('##FASTA'):
                        break
                    if line.startswith('##sequence-region'):
                        fields = line.split()
                        if len(fields) > 1 and fields[1] in excluded:
                            continue
                    elif not line.startswith('#') and line.strip():
                        if line.split('\t', 1)[0] in excluded:
                            continue
                        kept += 1
                    dst.write(line)
            if not kept:
                raise AuditError(f'{sample}: organellar exclusion removed all annotation features')

            seen, retained = set(), set()
            keep = False
            with op(entry['genome']) as src, gzip.open(temp / f'{sample}.fa.gz', 'wt', compresslevel=1) as dst:
                for line in src:
                    if line.startswith('>'):
                        fields = line[1:].split()
                        if not fields:
                            raise AuditError(f'{sample}: empty FASTA identifier')
                        seqid = fields[0]
                        if seqid in seen:
                            raise AuditError(f'{sample}: duplicate FASTA identifier {seqid}')
                        seen.add(seqid)
                        keep = seqid not in excluded
                        if keep:
                            retained.add(seqid)
                    elif not seen and line.strip():
                        raise AuditError(f'{sample}: sequence before FASTA header')
                    if keep:
                        dst.write(line)
            if set(excluded) - seen:
                raise AuditError(f'{sample}: organellar seqids absent from FASTA: {sorted(set(excluded) - seen)}')
            if not retained:
                raise AuditError(f'{sample}: organellar exclusion removed all genome sequences')
            json_write(temp / 'excluded_organelles.json', {'sample': sample, 'excluded': excluded,
                                                          'retained_contigs': len(retained), 'original_inputs': deps['inputs']})

        folder = stage(out / 'work' / 'nuclear_inputs' / sample, deps, build)
        filtered[sample] = {**entry, 'genome': folder / f'{sample}.fa.gz',
                            'annotation': folder / f'{sample}.gff.gz'}
        say(f'{sample}: excluded {len(excluded)} organellar contig(s): ' +
            ', '.join(f'{seqid} ({kind})' for seqid, kind in sorted(excluded.items())))
    return filtered
