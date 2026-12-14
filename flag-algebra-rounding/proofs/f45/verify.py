#!/usr/bin/env python3
"""Verify the certificates used for the unrestricted inducibility of F45."""
import argparse
from fractions import Fraction
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent
OLD = BASE/'prior'
DATA = BASE/'certificates'
TOOLS = BASE/'checks'
SEED = OLD/'seed'


def compare(out, path):
    assert json.loads(out) == json.loads(path.read_text()), path


def run(*args, capture=False):
    return subprocess.run(list(map(str,args)), check=True, cwd=BASE,
                          stdout=subprocess.PIPE if capture else None).stdout


def ten(work, threads):
    if not shutil.which('geng'):
        raise SystemExit("Install nauty's geng on PATH before running the ten-vertex check.")
    sys.path[:0] = [str(SEED),str(TOOLS)]
    from upper45 import run as upper
    from tables import load_tables
    from lift import coefficients
    compare(run(sys.executable, TOOLS/'template.py', '--cache',work,capture=True),
            DATA/'template.json')
    tables = load_tables()
    data = upper(work, threads, tables=tables)
    want = json.loads((OLD/'certificates/upper45.json').read_text())
    assert data == want, data
    print('PASS eight-, nine- and ten-vertex upper bounds.',flush=True)
    coefficients(work, tables=tables)
    del tables
    blocks = json.loads(gzip.decompress((OLD/'source/flags.json.gz').read_bytes()))
    with (work/'flags').open('w') as f:
        print(len(blocks),file=f)
        for b in blocks:
            print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=f)
    run('g++','-O3','-std=c++17','-fopenmp','-ftrapv',SEED/'products_rooted.cpp','-o',work/'rooted')
    run(work/'rooted',work/'flags',OLD/'source/hosts.g6',work/'rooted.bin')
    run(sys.executable,TOOLS/'second_lift.py',work)
    run(sys.executable,BASE/'rooted-weights/src/audit_host_scores.py',work,work,'--threads',threads)
    compare(run(sys.executable,TOOLS/'bounds.py',capture=True),DATA/'bounds.json')
    q = json.loads((DATA/'bounds.json').read_text())['penalties']
    assert Fraction(q['all']['density_upper']) < Fraction(9442,10**11)
    assert Fraction(q['pair']['density_upper']) < Fraction(810,10**10)
    print('PASS both six-vertex penalties on all 12,005,168 ten-vertex graphs.',flush=True)


def common_inputs():
    """Match the template and all thirteen edge lists across the proof steps."""
    info = json.loads((DATA/'template_data.json').read_text())
    graphs = {name:obj['edges'] for name,obj in info['forbidden_prime_graphs'].items()}
    assert len(graphs) == 13
    for part in ('core-absorption','rooted-weights','weight-rigidity'):
        assert graphs == json.loads((BASE/part/'certificates/detector-edges.json').read_text())
    for name in ('base45.txt','gens45.txt'):
        assert (BASE/'weight-rigidity/certificates'/name).read_bytes() == (OLD/'source'/name).read_bytes()
    assert (OLD/'certificates/masses45.json.gz').read_bytes() == (
        BASE/'rooted-weights/certificates/previous-masses45.json.gz').read_bytes()
    assert Fraction(25920*720,27**6-27) == Fraction(345600,7174453)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--part',choices=['all','seed','ten','local','weights'],default='all')
    args=p.parse_args()
    if not __debug__ or args.threads<1:
        raise SystemExit('Enable Python assertions and choose a positive thread count.')
    os.environ.update(OMP_NUM_THREADS=str(args.threads),OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1',PYTHONOPTIMIZE='')
    common_inputs()
    th=['--threads',args.threads]
    if args.part in ('all','seed'):
        compare(run(sys.executable,TOOLS/'template.py',capture=True),DATA/'template.json')
        compare(run(sys.executable,TOOLS/'verify_structure.py',capture=True),DATA/'rigidity.json')
        compare(run(sys.executable,OLD/'local/verify_mass45.py',capture=True),
                OLD/'certificates/verified-mass45.json')
        run(sys.executable,SEED/'second.py',*th,OLD/'certificates/coarse45')
        print('PASS template, partition and preliminary weight estimates.',flush=True)
    if args.part in ('all','ten'):
        with tempfile.TemporaryDirectory(prefix='f45-hosts-') as d:
            ten(Path(d).resolve(),args.threads)
    if args.part in ('all','local'):
        run(sys.executable,BASE/'variational/verify.py',*th)
        run(sys.executable,BASE/'core-absorption/verify.py',*th)
        run(sys.executable,BASE/'rooted-weights/verify.py',*th,'--independent')
    if args.part in ('all','weights'):
        run(sys.executable,BASE/'weight-rigidity/verify.py',*th)
    print('PASS F45',args.part,flush=True)


if __name__=='__main__':
    main()
