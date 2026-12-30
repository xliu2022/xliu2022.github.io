"""Replay selected finite checks in isolated temporary directories."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parent
GROUPS = ('R01', 'R02', 'R03', 'R04', 'Cone', 'R06', 'H6', 'R08', 'R09', 'R15', 'Flags', 'R18')

def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b''):
            sha.update(chunk)
    return sha.hexdigest()

def check_archive(group, expected, env):
    rel = 'checks/' + group + '.tar.xz'
    file = ROOT / rel
    if digest(file) != expected[rel]:
        raise ValueError('Failed checksum for ' + rel)
    with tempfile.TemporaryDirectory(prefix='turan-') as temp:
        with tarfile.open(file, 'r:xz') as arc:
            for member in arc:
                name = Path(member.name)
                if (not member.isfile() or name.is_absolute() or '..' in name.parts
                        or len(name.parts) < 2 or name.parts[0] != group):
                    raise ValueError('Unexpected archive entry ' + member.name)
                target = Path(temp) / name
                target.parent.mkdir(parents=True, exist_ok=True)
                with arc.extractfile(member) as src, target.open('xb') as dest:
                    shutil.copyfileobj(src, dest)
        print('Checking', group, flush=True)
        subprocess.run(['bash', 'run.sh'], cwd=Path(temp) / group, check=True, env=env)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('groups', nargs='*', metavar='GROUP',
                        help='Default: all. Options: ' + ', '.join(GROUPS))
    args = parser.parse_args()
    for group in args.groups:
        if group not in GROUPS:
            parser.error('unknown group: ' + group)
    expected = dict()
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        sha, name = line.split('  ', 1)
        expected[name] = sha
    if digest(ROOT / 'templates.py') != expected['templates.py']:
        raise ValueError('Failed checksum for templates.py')
    env = os.environ.copy()
    env.pop('PYTHONOPTIMIZE', None)
    env.setdefault('OMP_NUM_THREADS', '4')
    subprocess.run([sys.executable, '-IB', str(ROOT / 'templates.py')], env=env, check=True)
    for group in args.groups or GROUPS:
        check_archive(group, expected, env)
    print('PASS all selected finite checks')

if __name__ == '__main__':
    main()
