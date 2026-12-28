"""Integer tests for the Gram matrices. Floating point only suggests trial factors."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
os.environ['MKL_NUM_THREADS']='2'
from fractions import Fraction
from pathlib import Path
from math import lcm
from time import perf_counter
import numpy as np, numba as nb
from itertools import combinations
from nine import generate
import seven, odd
nb.set_num_threads(min(nb.get_num_threads(),12))
if not __debug__:raise RuntimeError("Assertions must be enabled")
dir0=Path(__file__).resolve().parent
start=perf_counter()
def log(*a):print(round(perf_counter()-start,2),*a,flush=True)

SCALE=1<<25
@nb.njit
def bounded(H):
    for i in range(len(H)):
        n=0
        for k in range(len(H)):
            n+=H[i,k]*H[i,k]
            if n>=1<<60:return False
    return True

@nb.njit(parallel=True)
def exact(M,H,B):
    n=len(H);bounds=np.zeros(n,np.int64)
    for i in nb.prange(n):
        s=0
        for j in range(n):
            hh=np.int64(0); hb=np.int64(0);bb=np.int64(0)
            for k in range(min(i,j)+1):
                hh+=H[i,k]*H[j,k]
                hb+=H[i,k]*B[j,k]+H[j,k]*B[i,k]
                bb+=B[i,k]*B[j,k]
            x=M[i,j]-hh
            if abs(x)>1<<35:
                s=-1;break
            # exact floor of SCALE*(M-LL^T) where L=H+B/SCALE
            v=x*SCALE-hb-((bb+SCALE-1)//SCALE)
            if abs(v)>1<<50:
                s=-1;break
            if i==j:s+=v
            else:s-=abs(v)+1
        bounds[i]=s
    return bounds.min()
def check_psd(M,t):
    assert M.dtype==np.int64 and np.array_equal(M,M.T)
    assert len(M)<=1056 and int(M.min())>-(1<<60) and int(M.max())<1<<60
    f=M.astype(float)
    # Choose a small positive diagonal shift using floating point.
    # Only the residual test on integers certifies the matrix.
    d=min(10**6,0.375*np.linalg.eigvalsh(f)[0])
    assert d>0
    for _ in range(14):
        try:
            L=np.linalg.cholesky(f-d*np.eye(len(M)))
        except np.linalg.LinAlgError:
            d/=4
            continue
        H=np.rint(L).astype(np.int64)
        B=np.rint((L-H)*SCALE).astype(np.int64)
        assert not np.triu(H,1).any() and not np.triu(B,1).any()
        assert H.min()>=-2**30 and H.max()<=2**30 and bounded(H)
        assert B.min()>=-2**24 and B.max()<=2**24
        v=exact(M,H,B)
        if v>0:return v
        break
    raise AssertionError((t,d,np.linalg.eigvalsh(f)[0],M.max(),v))
def counts(gs):
    p=np.zeros(64,np.int64)
    for g in range(64):
        p[g]=sorted(sum((g>>odd.bit(i,j))&1 for j in range(4)if j!=i) for i in range(4))==[1,1,2,2]
    return sum(p[odd.project(gs,s)]for s in combinations(range(9),4))
