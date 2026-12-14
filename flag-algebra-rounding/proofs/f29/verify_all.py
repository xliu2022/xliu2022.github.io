"""Regenerate the proof's finite data and run both exact certificate checks."""
import argparse,concurrent.futures,hashlib,json,os,shutil,subprocess,sys,tempfile,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def run(threads):
    begun=time.monotonic()
    if not __debug__:raise RuntimeError('Run Python without optimization flags.')
    # Some of the enumeration programs write new copies of the tables.
    # Run on a temporary copy to keep the distributed data unchanged.
    global ROOT
    with tempfile.TemporaryDirectory(prefix='f29-proof-') as tmp:
        ROOT=shutil.copytree(ROOT,Path(tmp)/'f29')
        tmp=Path(tmp);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(threads),PYTHONDONTWRITEBYTECODE='1')
        def call(command):subprocess.run([str(x) for x in command],check=True,cwd=ROOT,env=env)
        def cpp(name,path,extra=()):
            call(['g++','-std=c++17','-O3','-fopenmp',*extra,ROOT/path,'-o',tmp/name])
        def math_checks():
            call([sys.executable,'guidance/f29_check.py',tmp/'guidance.json'])
            assert (tmp/'guidance.json').read_bytes()==(ROOT/'guidance/f29_data.json').read_bytes()
            call([sys.executable,'checks/root_data.py']);cpp('audit_root','checks/audit_roots.cpp')
            call([tmp/'audit_root','checks/roots.tsv']);cpp('fault','checks/faults.cpp');cpp('free','checks/disjoint.cpp')
            call([tmp/'fault',tmp/'charges',tmp/'mixed']);call([tmp/'free',tmp/'disjoint'])
            for name in ('charges','mixed','disjoint'):
                assert (tmp/name).read_bytes()==(ROOT/f'checks/{name}.tsv').read_bytes()
            cpp('faultaudit','checks/audit_faults.cpp');call([tmp/'faultaudit',tmp/'charges',tmp/'mixed',tmp/'disjoint'])
            cpp('cubicaudit','checks/cubic_audit.cpp');call([tmp/'cubicaudit',tmp/'charges','checks/cubic.tsv'])
            # Recompute the polynomial a second way from unordered colour triples.
            sys.path.insert(0,str(ROOT/'checks'));from costs import cubics
            import numpy as np
            assert np.array_equal(cubics(),np.loadtxt(ROOT/'checks/cubic.tsv',dtype='int32'))
            call([sys.executable,'checks/local.py',tmp/'cover','--threads',str(threads)])
        def flag_checks():
            cpp('kernels','flags/hosts.cpp')
            for m,k in ((6,4),(6,5),(6,6)):
                path=tmp/f'seed{m}-{k}.tsv'
                with path.open('wb') as f:subprocess.run([tmp/'kernels',str(m),str(k),ROOT/'flags/hosts.g6'],stdout=f,check=True,cwd=ROOT,env=env)
                assert path.read_bytes()==(ROOT/'flags'/path.name).read_bytes()
            cpp('stationarity','flags/stationary.cpp',['-march=native'])
            cpp('conditional','flags/conditional.cpp')
            call([tmp/'stationarity',ROOT/'flags/hosts.g6',tmp/'stationary.bin'])
            call([tmp/'conditional',ROOT/'flags/hosts.g6',tmp/'stationary-second.bin',tmp/'pentagon.bin'])
            with (tmp/'stationary.bin').open('rb') as a,(tmp/'stationary-second.bin').open('rb') as b:
                while True:
                    x=a.read(1024*1024);assert x==b.read(1024*1024)
                    if not x:break
            call([sys.executable,'flags/verify.py',tmp,'base','plainseed','--build','--threads',str(threads)])
            call([sys.executable,'flags/independent.py',tmp,'--threads',str(threads)])
            call([sys.executable,'flags/second_exact.py',tmp])
            call([sys.executable,'checks/candidate.py'])
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            jobs=[pool.submit(fn) for fn in (math_checks,flag_checks)]
            for job in jobs:job.result()
        cert=ROOT/'certificates';seed=json.loads((cert/'plainseed-verified.json').read_text());second=json.loads((cert/'second-exact.json').read_text());local=json.loads((cert/'local.json').read_text())
        from fractions import Fraction as Q
        assert seed['strict'] and Q(seed['max_score'])<0 and Q(seed['rho'])<Q(local['tau_ppm'],10**6)
        assert seed['sha256']==second['plainseed']['scores_sha256']=='00228d33e2ff1a52f9e5f2898f72c9ce5f27edb1eed46ad7e5073fd2965933a0'
        assert second['base']['scores_sha256']=='9632335a59a27c55b209cf9824d67dfd3d772cf4e00566d8c9abd33bb3a41543'
        assert local['nodes']==21524498 and len(local['bands'])==12 and all(Q(q['pair_gain'])>Q(115,100000) and q['unresolved']==0 for q in local['bands'])
        print('PASS: all rational host scores, vertex coverage, repair gains, algebraic comparisons and threshold overlap.',flush=True)
        print(f'Elapsed {time.monotonic()-begun:.1f} seconds.',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=12);a=p.parse_args();assert a.threads>=1;run(a.threads)
