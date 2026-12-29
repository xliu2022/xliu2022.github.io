from pathlib import Path
import os,sys,itertools
from itertools import combinations,permutations
from fractions import Fraction as Q
import numpy as np,scipy.sparse as sp
from math import comb
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'weighted'/'sdp'))
sys.path.insert(0,str(here.parents[1]/'global'/'anchor'))
import generate as label
from meta import local
sys.path.insert(0,str(here.parent/'analytic'))
from rootLP import bit,sub,mask
def make(d,prods):
 A=d['code']
 v=np.full(1<<21,-1,'i4')
 for p in permutations(range(6)):v[sub(A,(*p,6))]=np.arange(len(A))
 assert np.min(v)>=0
 L=np.stack([v[sub(A,tuple(j for j in range(7) if j!=i)+(i,))] for i in range(7)]).T
 _,ix=np.unique(L.min(axis=1),return_index=True)
 assert len(ix)==1044
 L=L[ix]
 B=sp.csr_matrix((np.ones(L.size,'i8'),(np.arange(len(L)).repeat(7),L.flatten())),shape=(len(L),len(A)))
 F=B@prods
 U=A[ix]
 tag=np.array([label.T.get(i,-1) for i in range(32)])
 rings={sum(bit(c[i-1],c[i]) for i in range(5)):c for c in permutations(range(5))}
 T=np.array([[label.adjacent(i,j) for j in range(20)] for i in range(20)])
 C=np.zeros((4,1044),'i8')
 for a,b in combinations(range(7),2):
    V=[x for x in range(7) if x not in (a,b)]
    y=sub(U^((1<<21)-1),V)
    for key,cy in rings.items():
        ind=np.flatnonzero(y==key)
        def target(a):
            w=sum(((U[ind]&bit(a,V[j]))==0).astype('i8')<<i for i,j in enumerate(cy))
            return tag[w]
        i=target(a);j=target(b);l=(i>=0)&(j>=0)
        C[0,ind]+=1;C[1,ind]+=(l&(i!=j)&(T[i,j]==((U[ind]&bit(a,b))!=0)))
        C[2,ind]+=(i<0).astype(int)+(j<0).astype(int)
        C[3,ind]+=l*(20*(i==j)-1)
 out={'C':C.T,'hosts':U}
 for k in ['f','h','rF','rH','freq','PF','PH','M0','M1']:
    out[k]=B@d[k]
 assert F.shape[0]==1044 and min(F.data)>0
 return F,out
def blocks():
 z=0
 for b in local():
    t=b['t'];n=b['n'];g=b['root']
    if min(sub(g,p) for p in permutations(range(t)))==g:yield z,b
    z+=n*n
