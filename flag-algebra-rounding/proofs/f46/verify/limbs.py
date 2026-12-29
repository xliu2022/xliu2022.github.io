"""Optional independent Gram evaluation. Signed 21-bit digits, no C++ extension.
Use the literal permutation expansion, never the fast count file.
The arithmetic in this module consists solely of integer operations."""
from pathlib import Path
import os,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
if not __debug__: raise RuntimeError("Python assertions required")
RAD=1<<21
def pieces(a):
    assert a.dtype=='i8' and a.ndim==2 and int(a.min())>=-(1<<62) and int(a.max())<(1<<62)
    return [np.ascontiguousarray(a%RAD),np.ascontiguousarray((a//RAD)%RAD),np.ascontiguousarray(a//(RAD**2))]
def dot(a):
    n,w=a.shape
    assert w*3*(RAD-1)**2<1<<62
    A=pieces(a)
    z=np.zeros((n,n),dtype='i8')
    p=[z.copy()for _ in range(5)]
    for i in range(3):
        for j in range(i+1):
            q=A[i]@A[j].T
            p[i+j]+=q
            if i!=j:p[i+j]+=q.T
    r=0
    k=np.tril_indices(n)
    for t in p[::-1]: r=r*RAD+t[k].astype(object)
    return r
class Exact:
    def __init__(self,path):
        v=np.fromfile(Path(path)/'full','u4')
        starts=[];parts=[]
        k=0;n=0
        for _ in range(12346):
            m=int(v[k]);k+=2
            starts.append(n)
            assert 1<=m<=4*40320
            parts.append(v[k:k+2*m].reshape(-1,2))
            k+=2*m;n+=m
        assert k==len(v)
        self.idx,self.w=np.array(np.concatenate(parts).T,dtype='i8')
        self.starts=np.array(starts)
        assert self.w.min()>0 and self.w.max()<=40320
        assert np.add.reduceat(self.w,self.starts).max()<=4*40320
    def evaluate(self,terms):
        with ThreadPoolExecutor(int(os.environ.get("ALT_THREADS",6))) as pool:
            gram=np.concatenate(list(pool.map(dot,terms)))
        assert int(self.idx.max())<len(gram)
        v=gram;score=np.zeros(12346,dtype=object);place=1
        # Signed representation with symmetric 43-bit limbs.
        radix=2**43
        assert 4*40320*radix<2**63
        while (v!=0).any():
            v,lo=divmod_int(v,radix)
            add=lo.astype('i8')[self.idx]*self.w
            score+=place*np.add.reduceat(add,self.starts).astype(object)
            place*=radix
        return score
def divmod_int(v,r):
    u=v+r//2
    return u//r,u%r-r//2
def check(ev,z,res):
    second=Exact(ev.tmp)
    points=[None]*len(res)
    terms=[z['A%d'%i] for i in range(170)]
    if len(res)==1:
        points[0]=second.evaluate(terms)
        assert np.array_equal(res[0],2*points[0])
    else:
        assert len(res)==3
        # Evaluate the whole polynomial at 0, 1, and 1/2.
        for t,k in [(0,0),(1,2)]:
            points[k]=second.evaluate([np.vsplit(a,2)[t]for a in terms])
            assert np.array_equal(res[k],2*points[k])
        middle=[]
        for i,x in enumerate(terms):
            u,v=np.vsplit(x,2);w=z['A%d'%(170+i)]
            middle.append(np.hstack([u+v,w,w]))
        points[1]=second.evaluate(middle)
        assert np.array_equal(2*points[1],res[0]+2*res[1]+res[2])
    print('Independent integer limb arithmetic and literal permutations agree.',flush=True)
    return points
