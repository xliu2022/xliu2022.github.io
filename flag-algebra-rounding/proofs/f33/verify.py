"""Replay the finite checks for F33. No SDP solver or network access is needed."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from tempfile import TemporaryDirectory
import argparse
import gzip
import os
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "degree": ["g3", "g7", "g12", "g13", "g14", "g19", "h5", "m2", "m3"],
    "middle": ["H 2200", "M 5350", "L 13200", "La 8000", "Lb 8980", "Mp 1850", "Mg 640"],
    "separation": ["Hx 825", "Mq 2610", "Ha 185"],
    "final": ["Ha 174", "Lz 1533"],
}


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def manifest(path):
    return {name: h for h, name in (s.split('  ', 1) for s in path.read_text().splitlines())}


def run(args, extra=None, capture=False):
    p = subprocess.run([str(x) for x in args], cwd=ROOT, env={**os.environ, **(extra or {})},
                       stdout=subprocess.PIPE if capture else None, check=True)
    if capture:
        return p.stdout


def python(path, *args, **opts):
    return run([sys.executable, '-B', '-u', path, *args], **opts)


def compile_check(src, exe):
    run([*shlex.split(os.environ.get('CXX') or 'g++'), '-std=c++17', '-fopenmp',
         '-O3', '-ftrapv', src, '-o', exe])


def unpack(source, dest):
    dest.write_bytes(gzip.decompress(source.read_bytes()))


def flags(tmp, groups):
    exe = tmp/'audit'
    compile_check('audit.cpp', exe)
    hashes = manifest(ROOT/'degree/output.sha256')
    for group in groups:
        root = ROOT/group
        print('Checking', group, flush=True)
        for entry in GROUPS[group]:
            key = entry.split()[0]
            src = root/key
            d = tmp/group/key
            d.mkdir(parents=True)
            for f in src.iterdir():
                if f.suffix == '.gz':
                    unpack(f, d/f.stem)
                else:
                    (d/f.name).write_bytes(f.read_bytes())
            if group != 'degree':
                check((d/'claim.txt').read_text().strip() == entry, 'wrong claim: '+entry)
            print(group, entry, flush=True)
            if group != 'degree' or key.startswith('g'):
                out = python(root/'markedcheck.py', d, capture=True)
                print(out.decode(), end='', flush=True)
                check(b'5096 marked graphs' in out and b'PASS marked' in out, 'marked types')
                if group == 'degree':
                    check(sha256(out).hexdigest() == hashes[key+'/marked'], key+' marked output')
            out = run([exe, 'hosts.g6', d/'proof.txt', d/'scores'], capture=True)
            print(out.decode(), end='', flush=True)
            check(b'complete 12346 hosts' in out and b'PASS all strict' in out, 'eight-point check')
            if group == 'degree':
                check(sha256(out).hexdigest() == hashes[key+'/verify'], key+' verification output')
        if group == 'degree':
            for name, src in [('s6', 'auditseed'), ('h4', 'audit4')]:
                print(name, flush=True)
                compile_check(root/(src+'.cpp'), tmp/name)
                cert = tmp/(name+'.txt')
                unpack(root/(name+'.txt.gz'), cert)
                run([tmp/name, 'hosts.g6', cert, tmp/(name+'.scores')])


def estimates(tmp):
    for path in ['degree/lower33', 'degree/cut', 'degree/rates', 'middle/params',
                 'middle/same', 'separation/bridge', 'separation/ml/roles', 'separation/low']:
        python(path+'.py')
    compile_check('separation/ml/check.cpp', tmp/'ml')
    run([tmp/'ml'])
    for script in ['verify', 'mcheck', 'roles', 'aux', 'scalar', 'joint']:
        python('estimates/'+script+'.py')
    for script in ['hm7', 'extra', 'one']:
        modules = 'template/AA/wide' if script == 'one' else 'estimates'
        python('separation/hm/'+script+'.py', extra={'PYTHONPATH': str(ROOT/modules)})


def template():
    for script in ['roles', 'check', 'audit', 'scalar']:
        python('template/'+script+'.py')
    python('template/AA/replay.py', '--prior')


def intervals(tmp):
    for path in ['five/check', 'boost/kappa', 'all/base']:
        python('final/'+path+'.py')
    exe = tmp/'intervals'
    compile_check('final/all/verify.cpp', exe)
    lines = run([exe], capture=True).decode().splitlines()
    check(len(lines) == 1001, 'incomplete interval run')
    counts = Counter()
    total = 0
    for line in lines[:-1]:
        status, k, n = line.split()
        check(status == 'PASS' and int(n) > 0, line)
        counts[int(k)] += 1
        total += int(n)
    check(counts == Counter(range(1000)), 'missing or repeated interval')
    check(total == 236727205 and lines[-1] == f'Total {total}', 'incorrect box total')
    print('PASS 1000 slices,', total, 'terminal boxes', flush=True)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit('Run Python 3.10 or later with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=['all', 'flags', 'estimates', 'template', 'final'], default='all')
    parser.add_argument('--threads', type=int, default=4, help='OpenMP threads for host and interval checks')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('use a positive number of threads')
    for key in ['PYTHONOPTIMIZE', 'PYTHONPATH']:
        os.environ.pop(key, None)
    os.environ.update(OMP_NUM_THREADS=str(args.threads), PYTHONDONTWRITEBYTECODE='1',
                      OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for name, digest in manifest(ROOT/'SHA256SUMS').items():
        check(sha256((ROOT/name).read_bytes()).hexdigest() == digest, name)
    with TemporaryDirectory(prefix='f33-') as d:
        tmp = Path(d)
        if args.part in ('all', 'flags'):
            flags(tmp, GROUPS)
        if args.part in ('all', 'estimates'):
            estimates(tmp)
        if args.part in ('all', 'template'):
            template()
        if args.part == 'final':
            flags(tmp, ['final'])
        if args.part in ('all', 'final'):
            intervals(tmp)
    print('PASS F33', args.part)


if __name__ == '__main__':
    main()
