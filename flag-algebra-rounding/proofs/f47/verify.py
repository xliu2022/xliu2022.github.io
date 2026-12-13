"""Replay the exact six-vertex Petersen certificates, including both seed implementations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CERT = ROOT / 'certificates'
sys.path.insert(0, str(ROOT/'local'))
from template import E, good, graph_id, labels
from check_grid import check as check_grid
from root_polynomials import upper_sqrt
from itertools import combinations


def definitions():
    for f, edges in [(47, E[47])]:
        def adj(u,v):
            i,j = sorted((u,v))
            return f'{i}{j}' in edges
        for size in range(2,6):
            for block in combinations(range(6),size):
                assert any(len({adj(u,v) for v in block}) == 2 for u in set(range(6))-set(block))
        assert len(graph_id(edges)) == 360
        sets = [tuple(map(int,row.split())) for row in (ROOT/f'local/F{f}-sets.txt').read_text().splitlines()]
        assert good(f) == sets and len(sets) == 60
    for i,j in combinations(range(10),2):
        assert sum(bool(labels[i]&labels[k]) != bool(labels[j]&labels[k]) for k in set(range(10))-{i,j}) >= 4
    assert Q(60*math.factorial(6),10**6-10) == Q(480,11111)


def verify(sage, threads):
    if not __debug__:
        raise RuntimeError('Run without -O')
    definitions()
    with tempfile.TemporaryDirectory(prefix='Petersen-verify-') as t:
        tmp = Path(t)
        env = dict(os.environ, DOT_SAGE=str(tmp/'sage'), OMP_NUM_THREADS=str(threads),
                   OPENBLAS_NUM_THREADS='1', PYTHONOPTIMIZE='')
        env.pop('PETERSEN_TABLE_CACHE',None)
        def run(args, **options):
            return subprocess.run(list(map(str,args)),cwd=ROOT,env=env,check=True,
                                  stdout=subprocess.PIPE,**options).stdout
        def cc(name, path, *flags):
            dest = tmp/name
            run(['g++','-O3','-std=c++17','-fopenmp',path,*flags,'-o',dest])
            return dest
        def compare(actual,path):
            assert json.loads(actual)==json.loads(path.read_text()), path
        folders = [CERT/'seed47']

        def primary():
            code = "import sys,pickle;sys.path.insert(0,'seed');from tables import load_tables;pickle.dump(load_tables(),open(sys.argv[1],'wb'))"
            cache = tmp/'tables.pkl'
            run([sage,'-python','-c',code,cache])
            for folder in folders:
                result = tmp/(folder.name+'.json')
                run(['env',f'PETERSEN_TABLE_CACHE={cache}',sage,'-python','seed/certify.py',folder,'--out',result])
                compare(result.read_bytes(),folder/'verified.json')
            assert Q(json.loads((CERT/'seed47/verified.json').read_text())['seed']) < Q(20,10**6)
            print('PASS  labelled enumeration and exact Gram factors for F47',flush=True)

        def second():
            run([sys.executable,'seed/second.py','--threads',threads,*folders])
            print('PASS  independent seed classifier, root-subset enumeration and all exact host scores',flush=True)

        def local_tables():
            profiles=cc('profiles','local/profiles.cpp')
            doubles=cc('double','local/double_profiles.cpp')
            census=cc('independent','local/independent.cpp')
            chambers=cc('masses','local/chambers.cpp')
            for f in (47,):
                prefix=tmp/f'F{f}'
                run([profiles,f,prefix])
                run([doubles,f,str(prefix)+'-double.tsv'])
                for kind in ('root','pair','sensitivity','double'):
                    name=f'F{f}-{kind}.tsv'
                    assert (tmp/name).read_bytes()==(ROOT/'local'/name).read_bytes(),name
                run([census,f,prefix])
                report=run([chambers,ROOT/f'local/F{f}-sets.txt'])
                compare(report,CERT/f'masses{f}.json')
                assert not json.loads(report)['unresolved']
            print('PASS  F47, primality, pair & root tables and all 30,240 mass chambers',flush=True)

        def profile():
            grid=cc('grid','local/root_grid.cpp')
            cover=cc('cover','local/root_cover.cpp')
            for f,eta,rad,degree,budget in [(47,20,4473,16500,30000)]:
                prefix=tmp/f'grid-{f}-'
                power=tmp/f'power-{f}.tsv'
                run([sys.executable,'local/root_polynomials.py',f,eta,power])
                run([grid,power,prefix])
                check_grid(f,eta,power,prefix)
                assert Q(rad,10**6)**2>=Q(eta,10**6)
                args=[prefix,eta,rad,degree,0,30240,budget]
                report=run([cover,*args])
                ref=CERT/'root47-small.json'
                pair=run([sys.executable,'local/check_pairs.py',f,eta,rad,degree])
                compare(pair,CERT/'repair47-small.json')
                assert 30*min(Q(v['net']) for v in json.loads(pair).values())>Q(7,100)
                result=json.loads(report)
                assert result['range']==[0,30240] and result['unresolved']==0
                # Floating point may pick different separating weights, all checked in integers.
                assert json.loads(ref.read_text())['unresolved']==0
                print(f'PASS  F{f} root continuum and strictly positive rational repair gain',flush=True)
        with ThreadPoolExecutor(2) as pool:
            for task in [pool.submit(fn) for fn in (primary,second,profile,local_tables)]:
                task.result()
    print('PASS  Petersen F47 certificate suite',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--threads',type=int,default=12)
    parser.add_argument('--sage',default=shutil.which('sage') or '/home/dell/sage/sage')
    args=parser.parse_args()
    if args.threads<1:
        parser.error('--threads must be positive')
    verify(str(Path(shutil.which(args.sage) or args.sage).resolve()),args.threads)
