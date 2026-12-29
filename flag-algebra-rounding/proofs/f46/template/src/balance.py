"""R8: centered tensor norms for the automatic mass bound."""
if not __debug__:raise RuntimeError("Enable assertions")
from itertools import permutations, combinations as C

from math import factorial as fac, comb
from fractions import Fraction as Q
import numpy as np
F=[(0,1),(0,2),(0,3),(1,3),(1,5),(4,5)]
E=list(C(range(8),2))
def edge(i,j):return int(i!=j and bool(set(E[i])&set(E[j])))
def slot(i,j):return comb(max(i,j),2)+min(i,j)
G=np.array([[edge(i,j) for j in range(28)] for i in range(28)],dtype='i4')
LUT=np.zeros(32768,dtype='?')
for p in permutations(range(6)):LUT[sum(1<<slot(p[i],p[j]) for i,j in F)]=True
T=np.array(list(C(range(28),6)),dtype='i4')
T=T[LUT[sum(G[T[:,i],T[:,j]]<<slot(i,j) for i,j in C(range(6),2))]]
U=[]
for j in range(7):
 ix=np.array(list(C(range(6),j)),dtype='i4')
 ar=T[:,ix]@(np.int64(28)**np.arange(j))
 counts=np.unique(ar,return_counts=True)[1]
 U.append(int(counts@counts))

assert len(T)==40320
assert U==[1625702400,2090188800,975421440,206115840,20482560,967680,40320]
bounds=[Q('27.47'),184,880,4460]
for k in range(3,7):
 v=sum(comb(k,j)*Q(-1,28)**(k-j)*(fac(6-j)//fac(6-k))**2*fac(j)*U[j] for j in range(k+1))
 assert 0<=v*Q(720,fac(k)*28**(6-k))**2<bounds[k-3]**2
assert Q(720*1152,28**4)>Q('1.349')

assert Q(720*40320,28**6-28)==Q(38400,637421)
for a,b in C(range(28),2):
    assert np.count_nonzero(np.any(T==a,1)&np.any(T==b,1))==(1440 if G[a,b] else 1728)
for r in range(2,6):
    for t in C(range(6),r):
        assert any(0<sum(tuple(sorted((v,u)))in F for v in t)<r for u in set(range(6))-set(t))
print('Prime target, construction and centered tensor bounds checked',U)
