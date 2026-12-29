"""Seven iid draws. Independent of the solver and of previous flag tables."""
from pathlib import Path
from itertools import permutations,combinations
from math import comb,factorial
from fractions import Fraction as Q
import numpy as np
if not __debug__:raise RuntimeError("assertions required")
n=1<<40
def bit(a,b):
 i,j=sorted((a,b));assert i<j
 return 1<<(j*(j-1)//2+i)
def image(g,p):
 return sum((((g&bit(p[i],p[j]))!=0)*bit(i,j)) for j in range(len(p)) for i in range(j))
def rank(n,t):
 m=comb(t,2)
 v=np.arange(1<<(comb(n,2)-m),dtype='i8')<<m
 key=np.minimum.reduce([image(v,tuple(range(t))+p) for p in permutations(range(t,n))])
 a,b=np.unique(key,return_inverse=True)
 return b.reshape(-1),len(a)
def ordered(hosts):
 assert len(hosts)==1044 and min(hosts)>=0 and max(hosts)<1<<21
 Y=np.empty((5040,len(hosts)),dtype='i4')
 for j,p in enumerate(permutations(range(7))):Y[j]=image(hosts,p)
 assert len(set(map(int,Y.min(0))))==1044
 assert min(np.bincount(Y.ravel(),minlength=1<<21))>0
 return Y
import os,scipy.sparse as sp
base=Path(__file__).resolve().parent
def indicators(Y):
    h=np.zeros(32768,'i4')
    for p in permutations(range(6)):
        h[sum(bit(p[i],p[j]) for i,j in [(0,1),(0,2),(0,3),(0,5),(1,2),(1,3),(4,5)])]=1
    assert sum(h)==360
    f=h[Y&32767];fl=h[(Y&32767)^1]
    R=Y>>15; A=R&1;B=R>>1 &1
    mask=(Y&1023)==1023
    tab=np.full(32,-1)
    for j in range(5):tab[31^(1<<j)]=j;tab[1<<j]=j+5
    u=tab[(Y>>10)&31];v=tab[R&31]
    ok=(u>=0)&(v>=0)
    good=(u//5==v//5)^(u%5==v%5)
    # Boolean XOR, with i=j giving False.
    edge=(Y>>20)&1
    err=(mask&ok&(edge!=good))
    bad=(mask&(u<0))
    out=dict(f=f.sum(0),k=mask.sum(0),e=err.sum(0),z=bad.sum(0),d=A.sum(0),a=(f*A).sum(0),aa=(f*(1-A)).sum(0))
    for j in range(3,6):out['k'+str(j)]=((Y&((1<<comb(j,2))-1))==((1<<comb(j,2))-1)).sum(0)
    for j in [0,1]:
        for k in [0,1,2]:
            out['r'+str(3*j+k)]=((f-fl)*((A+B==k)&((Y&1)==j))).sum(0)
    for j in (1,2,3,4):
        out['code'+str(j)]=(mask&(np.array([i.bit_count() for i in range(32)])[R&31]==j)).sum(0)
    return out
def products(Y):
 for t in (1,3,5):
    b=comb(t,2);m=(7+t)//2
    flags,size=rank(m,t)
    sel=[bit(i,k) for k in range(m,7) for i in range(k) if i<t or i>=m]
    rows=Y&((1<<b)-1)
    left=flags[(Y>>b)&(len(flags)-1)]
    right=flags[sum(((Y&v)!=0).astype('i4')<<i for i,v in enumerate(sel))]
    for root in range(1<<b):
        perm=list(permutations(range(t)))
        if min(image(root,p) for p in perm)!=root:continue
        au=sum(image(root,p)==root for p in perm)
        i,j=np.where(rows==root)
        ind=left[i,j]*size+right[i,j]
        M=sp.csr_matrix((np.full(len(i),factorial(t)//au,'i4'),(j,ind)),shape=(Y.shape[1],size**2))
        yield (t,root,size),M
