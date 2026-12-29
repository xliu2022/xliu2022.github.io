"""Standalone integer verification. Run with Python 3 in normal mode."""
import os,sys,subprocess,tempfile
from pathlib import Path
from fractions import Fraction as Q
if set(sys.argv[1:])-{'local','flags'}:raise SystemExit("Use no arguments, or local or flags.")
if not __debug__ or os.getenv('PYTHONOPTIMIZE'):raise RuntimeError("Enable Python assertions")
K=Path(__file__).resolve().parent
os.chdir(K)
def run(*args):
    print('+',*args,flush=True)
    subprocess.run(args,check=True)
def py(name,*args):
    run(sys.executable,'-B','-u',name,*args)
def build(name,exe):
    run('g++','-O3','-std=c++17','-march=native','-fopenmp','-Itemplate/src',name,'-o',exe)
sys.dont_write_bytecode=True
os.environ.update(K=str(K),O=str(K/'ordinary'),I=str(K/'sparse'),R=str(K/'template'),OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
os.environ.setdefault('OMP_NUM_THREADS','12')
os.environ.update(ALTCHECK='1',CROSSPOS='1')
os.environ.setdefault('ALT_THREADS','6')
sys.path.insert(0,str(K/'verify'))
with tempfile.TemporaryDirectory(prefix='recheck46.')as tmp:
    w=Path(tmp)
    os.environ.update(W=tmp,D=str(K/'cert'))
    (w/'tail').mkdir();(w/'mass').mkdir()
    if 'local' in sys.argv or not sys.argv[1:]:
        py('template/src/balance.py')
        py('local/consequences.py')
        py('local/charges.py')
        py('template/src/check_root.py')
        build('local/records.cpp',w/'records')
        run(w/'records',w/'labelled')
        py('local/recount.py',w/'labelled')
        build('local/multiset.cpp',w/'multiset')
        py('local/exactmass.py',w/'multiset')
        py('local/frobenius.py',w/'actual.json')
        assert (w/'actual.json').read_bytes()==Path('cert/mass/centered.json').read_bytes()
        py('ordinary/local/fourth.py')
        build('local/ordered.cpp',w/'ordered')
        run(w/'ordered',w/'dense')
        py('local/ordered.py',w/'dense')
        build('local/relax.cpp',w/'relax')
        run(w/'relax','ordinary/flag/hosts.g6',w/'tail/data')
        build('local/directrows.cpp',w/'directrows')
        run(w/'directrows',w/'labelled',w/'tail/data')
        py('local/verify_core.py')
    if 'flags' in sys.argv or not sys.argv[1:]:
        import flag,short
        A=flag.setup(w/'table')
        import numpy as np
        if (w/'tail/data').exists():
            raw=np.fromfile(w/'tail/data','i4').reshape(12346,-1)
            i=raw[:,0]
            lookup=np.memmap(w/'table/map8',dtype='u2',mode='r')
            assert np.array_equal(lookup[i],np.arange(12346))
            assert np.array_equal(lookup[i[:,None]^(1<<np.arange(28))],raw[:,5:33])
            print('All root orbits and neighbours agree with the eight-point catalog.')

        short.check(A)
    print('PASS for',sys.argv[1:]or 'F46 local inequalities and global seven-cycle certificate',flush=True)
