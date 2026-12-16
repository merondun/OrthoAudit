"""Small, shared I/O and restart primitives."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

from . import __version__


# share of the other assemblies that must hold an orthogroup exactly once for it to be a completeness marker
MARKER_FRACTION = .9


class AuditError(ValueError):
    pass


def marker_fraction(text):
    number = float(text)
    if not 0 < number <= 1:
        raise argparse.ArgumentTypeError('must be above 0 and at most 1')
    return number


def say(message):
    print(f'[{time.strftime("%H:%M:%S")}] {message}', file=sys.stderr, flush=True)


def op(path):
    with open(path, 'rb') as handle:
        compressed = handle.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt', encoding='utf-8-sig') if compressed else open(path, encoding='utf-8-sig')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def json_write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.json-', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as handle:
            json.dump(value, handle, sort_keys=True, indent=2)
            handle.write('\n')
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def json_read(path):
    return json.loads(Path(path).read_text())


def table(path, fields, rows):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def read_table(path):
    with op(path) as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def fasta(path):
    name, chunks, seen = None, [], set()
    with op(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            if line.startswith('>'):
                if name is not None:
                    if not chunks:
                        raise AuditError(f'{path}: empty FASTA record {name}')
                    yield name, ''.join(chunks)
                tokens = line[1:].split()
                if not tokens or tokens[0] in seen:
                    raise AuditError(f'{path}:{number}: empty or duplicate FASTA identifier')
                name, chunks = tokens[0], []
                seen.add(name)
            else:
                if name is None or any(c.isspace() for c in line.strip()):
                    raise AuditError(f'{path}:{number}: sequence before header or internal whitespace')
                chunks.append(line.strip())
    if name is not None:
        if not chunks:
            raise AuditError(f'{path}: empty FASTA record {name}')
        yield name, ''.join(chunks)
    else:
        raise AuditError(f'{path}: no FASTA records')


@contextmanager
def lock(folder):
    # kernel locks release on crashes and do not require deleting stale lock files
    import fcntl
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / '.annotaudit.lock', 'a+') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise AuditError(f'another orthoaudit process is writing to {folder}') from None
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def command(args, log, stdout=None):
    args = list(map(str, args))
    say('+ ' + shlex.join(args))
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    with open(log, 'a') as err:
        err.write('\n+ ' + shlex.join(args) + '\n')
        err.flush()
        out = open(stdout, 'w') if stdout else err
        try:
            proc = subprocess.Popen(args, stdout=out, stderr=err, start_new_session=True)
            try:
                while True:
                    try:
                        code = proc.wait(timeout=30)
                        break
                    except subprocess.TimeoutExpired:
                        say(f'{Path(args[0]).name} running; log: {log}')
            except BaseException:
                import signal
                os.killpg(proc.pid, signal.SIGTERM)
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                raise
            if code:
                raise AuditError(f'{args[0]} exited {code}; see {log}')
        finally:
            if stdout:
                out.close()


def tool_info(names):
    result = {}
    for name in names:
        path = shutil.which(name)
        if not path:
            raise AuditError(f'missing executable: {name}; install environment.yml')
        flag = 'version' if name == 'diamond' else '--version' if name != 'orthofinder' else '-h'
        try:
            p = subprocess.run([path, flag], capture_output=True, text=True, timeout=30)
            version = (p.stdout + p.stderr).strip()[:1600]
        except subprocess.TimeoutExpired:
            raise AuditError(f'{name}: version probe timed out') from None
        result[name] = {'path': str(Path(path).resolve()), 'version': version, 'binary_sha256': digest(path)}
    return result


def valid_stage(folder, key):
    try:
        receipt = json_read(folder / 'complete.json')
        if receipt['key'] != key or not receipt['outputs']:
            return False
        return all((folder / p).is_file() and digest(folder / p) == h for p, h in receipt['outputs'].items())
    except (OSError, ValueError, KeyError):
        return False


def stage(folder, inputs, build):
    folder = Path(folder)
    key = signature({'version': __version__, 'inputs': inputs})
    if valid_stage(folder, key):
        say(f'skip {folder.name}: verified completed outputs')
        return folder
    if folder.exists() and not (folder / 'complete.json').is_file() and not (folder / '.annotaudit-stage.json').is_file():
        raise AuditError(f'refusing to replace an unrecognized directory: {folder}; use a fresh --outdir')
    folder.parent.mkdir(parents=True, exist_ok=True)
    say(f'start {folder.name}')
    with tempfile.TemporaryDirectory(prefix=f'.{folder.name}-', dir=folder.parent) as temp:
        temp = Path(temp)
        json_write(temp / '.annotaudit-stage.json', {'owner': 'annotaudit', 'stage': folder.name})
        build(temp)
        outputs = {str(p.relative_to(temp)): digest(p) for p in sorted(temp.rglob('*')) if p.is_file()}
        if not outputs:
            raise AuditError(f'{folder.name}: stage produced no outputs')
        json_write(temp / 'complete.json', {'key': key, 'outputs': outputs, 'version': __version__})
        old = folder.with_name('.' + folder.name + '.previous')
        if old.exists():
            shutil.rmtree(old)
        if folder.exists():
            folder.replace(old)
        try:
            temp.replace(folder)
        except BaseException:
            if old.exists():
                old.replace(folder)
            raise
        if old.exists():
            shutil.rmtree(old)
    return folder
