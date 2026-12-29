"""Exact integer evaluation of 170 eight-vertex flag blocks on 12,346 hosts."""
from pathlib import Path
import ctypes as c
import importlib.util
import os
import subprocess
import sys
import tempfile
import numpy as np

if not __debug__:
    raise RuntimeError('Do not disable assertions')
HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / 'six'
SOURCE = PREVIOUS / 'witness'
sys.path.insert(0,str(SOURCE))
import common
if Path(common.__file__).resolve() != SOURCE / 'common.py':
    raise ImportError('Unexpected module named common')
spec = importlib.util.spec_from_file_location('witness_audit', SOURCE/'audit.py')
wa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wa)
from cross import audit_roles

class Evaluator:
    """Construct once in an empty temp dir. Raw factor scaling is caller-supplied."""
    def __init__(self, tmpdir):
        self.tmp = t = Path(tmpdir).resolve()
        t.mkdir(parents=True, exist_ok=True)
        for output in ('counts','full','flags','flags.targets','role.npy','role',
                       'literal','products','gram8.so'):
            p = t/output
            if p.exists() or p.is_symlink():
                raise FileExistsError(f'Please supply a fresh temporary directory: {p}')
        common.build(t)
        common.literal(t)
        wa.audit_types()
        self.raw = np.load(t/'role.npy',allow_pickle=False)
        audit_roles(self.raw)
        self.rows = wa.products(t)
        self.dims = np.array([b['n'] for b in common.BLOCKS],dtype='u4')
        assert self.dims.shape==(170,) and self.dims.min()>0 and self.dims.max()<=272
        self.length=sum(int(n)*(int(n)+1)//2 for n in self.dims)
        count=np.cumsum([0]+[len(r) for r in self.rows],dtype='i8')
        assert len(count)==12347 and 0<count[-1]<2**32
        self.first=count.astype('u4')
        self.hits=np.require(np.concatenate(self.rows),dtype='u4',requirements=['C','A'])
        assert self.hits.shape==(count[-1],2) and self.hits[:,0].max()<self.length
        self.total=max(map(int,np.add.reduceat(self.hits[:,1],self.first[:-1],dtype='u8')))
        assert self.total<=4*40320
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-march=native','-fopenmp','-fPIC',
                        '-shared', HERE/'gram8.cpp','-o',t/'gram8.so'],check=True)
        self.lib=c.CDLL(str(t/'gram8.so'))
        self.lib.gram_integer.argtypes=[c.c_int]+[c.c_void_p]*6
        self.lib.gram_integer.restype=c.c_int
        self.bits=None

    def eval(self, factors, *, wide=False):
        """Return the unscaled integer gram[h], counting both orientations."""
        if hasattr(factors,'keys'):
            factors=[factors['A'+str(j)] for j in range(len(self.dims))]
        if len(factors)!=len(self.dims):raise ValueError('Expected 170 factor matrices')
        gs=[]
        bound=0
        for i,(a,n) in enumerate(zip(factors,self.dims)):
            g=np.asarray(a)
            if g.ndim!=2 or g.shape[0]!=n or not 0<=g.shape[1]<2**32:
                raise ValueError(f'Invalid shape for A{i}: {g.shape}')
            if g.dtype.kind!='i' or g.dtype.itemsize>8:
                raise TypeError(f'A{i} requires a signed integer dtype up to int64')
            g=np.require(g,dtype='i8',requirements=['C','A'])
            gs.append(g)
            # int() BEFORE negation handles INT64_MIN exactly.
            w=max(int(g.max(initial=0)),-int(g.min(initial=0)))
            bound=max(bound,g.shape[1]*w*w)
        # Every prefix sum is smaller in absolute value than 2**191, even
        # for int64 endpoints, since width < 2**32 and total <= 4*40320.
        self.bound=bound*max(1,self.total)
        self.bits=bits=192 if wide or self.bound>=1<<127 else 128
        if self.bound>=1<<(bits-1):raise OverflowError('Insufficient accumulator width')
        widths=np.asarray([a.shape[1] for a in gs],dtype='u4')
        addr=(c.c_void_p*len(gs))(*(a.ctypes.data for a in gs))
        out=np.empty((12346,3),dtype='u8')
        code=self.lib.gram_integer(bits,self.dims.ctypes.data,widths.ctypes.data,addr,
                                   self.first.ctypes.data,self.hits.ctypes.data,out.ctypes.data)
        if code:raise RuntimeError(f'integer Gram evaluation failed ({code})')
        lo,mid=out[:,:2].T.astype(object)
        hi=out[:,2].view('i8').astype(object)
        z=lo+(mid+hi*(1<<64))*(1<<64)
        assert max(abs(z))<=self.bound and type(z[0]) is int
        return z
