"""Replay all density and stability certificates from this directory."""
if not __debug__:raise RuntimeError('Run without Python optimization flags')
import argparse,gzip,json,os,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parent;CERT=ROOT/'certificates'
CASES={34:(4,2000,9000),62:(12,3500,12000)}
def run_all(sage,threads):
    with tempfile.TemporaryDirectory(prefix='GI3462-audit-') as folder:
        t=Path(folder)
        env=dict(os.environ,DOT_SAGE=str(t/'sage'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(threads),PYTHONOPTIMIZE='')
        def run(args):
            return subprocess.run(list(map(str,args)),cwd=ROOT,env=env,check=True,stdout=subprocess.PIPE,text=True).stdout
        def equal(data,path):
            assert json.loads(data)==json.loads(path.read_text()),path
        def compile(src):
            exe=t/Path(src).stem
            run(['g++','-O3','-std=c++17','-fopenmp',src,'-o',exe]);return exe
        def primary():
            run([sage,'-python','seed/verify_seed.py','--threads',threads,'--out',t/'seed.json'])
            equal((t/'seed.json').read_text(),CERT/'seed-verified.json')
            for f in CASES:
                name=f'F{f}-scores.txt.gz'
                assert gzip.decompress((t/name).read_bytes())==gzip.decompress((CERT/name).read_bytes())
            print('PASS  exact Gram scores and full labelled graph coverage',flush=True)
        def secondary():
            run([sys.executable,'seed/verify_second.py','--threads',threads,'--out',t/'independent.json'])
            equal((t/'independent.json').read_text(),CERT/'seed-independent.json')
            print('PASS  independent seed embeddings, flag products and all host scores',flush=True)
        def profile():
            exe=compile('local/check_roots.cpp')
            for f,params in CASES.items():
                equal(run([exe,f,*params,f'local/F{f}-root.tsv']),CERT/f'F{f}-root-boxes.json')
            print('PASS  both continuous profile domains by rectangular subdivision',flush=True)
        def simplex():
            exe=compile('local/bernstein_roots.cpp')
            for f,params in CASES.items():
                equal(run([exe,f,*params,f'local/F{f}-root.tsv']),CERT/f'F{f}-root-bernstein.json')
            print('PASS  both continuous profile domains by simplex Bernstein subdivision',flush=True)
        def local():
            exe=compile('local/audit_counts.cpp')
            for f,params in CASES.items():
                equal(run([exe,f,f'local/F{f}']),CERT/f'F{f}-audit-counts.json')
                fractions=run([sys.executable,'local/check_pairs.py',f,*params])
                equal(fractions,CERT/f'F{f}-repair.json')
                assert all(30*Fraction(obj['net'])>(Fraction(3,20) if f==34 else Fraction(3,10)) for obj in json.loads(fractions).values())
            equal(run([sys.executable,'local/audit_pairs.py']),CERT/'repair-independent.json')
            equal(run([sys.executable,'local/defects.py']),CERT/'defects.json')
            equal(run([sys.executable,'local/recursion.py']),CERT/'recursion.json')
            equal(run([sage,'-python','local/audit_recursion.py']),CERT/'recursion-independent.json')
            print('PASS  exhaustive local tables, pair gains, algebraic isolation and uniqueness',flush=True)
        with ThreadPoolExecutor(max_workers=5) as pool:
            futures=[pool.submit(fn) for fn in [primary,secondary,profile,simplex,local]]
            for item in futures:item.result()
    print('PASS  F34 and F62 theorem certificate suites',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=12);p.add_argument('--sage',default=shutil.which('sage') or '/home/dell/sage/sage')
    args=p.parse_args();assert args.threads>0;run_all(args.sage,args.threads)
