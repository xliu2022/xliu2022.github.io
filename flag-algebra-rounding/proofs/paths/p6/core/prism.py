"""Basic finite sets and exact metric for the pentagonal prism."""
from itertools import combinations, permutations, product, combinations_with_replacement
from math import factorial,prod,comb,perm
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
import numpy as np
if not __debug__:raise RuntimeError('Run without -O')
here=Path(__file__).resolve().parent
def adj(i,j):
 return int(abs(i-j)==5 or (i//5==j//5 and abs(i-j) in (1,4)))
@lru_cache(None)
def edges(n):return [(i,j) for j in range(n) for i in range(j)]
def bit(i,j):
 if j<i:i,j=j,i
 assert 0<=i<j<=5
 return 1<<(j*(j-1)//2+i)
def mask(pairs):return sum(bit(i,j)for i,j in pairs)
P=sorted(set(mask(zip(p,p[1:]))for p in permutations(range(6))))
assert len(P)==360
def graph(t):return mask((i,j)for i,j in edges(len(t))if adj(t[i],t[j]))
H=[t for t in combinations(range(10),6)if graph(t)in P]
assert len(H)==60
row=(19477,1477,-8603,-8603,1477,-9973,-5173,7547,7547,-5173)
Z=[[row[5*((i//5)^(j//5))+(j-i)%5]for j in range(10)]for i in range(10)]
def pd(A):
 assert A.dtype==object and np.array_equal(A,A.T)
 a=A.copy();prev=1
 for _ in range(len(A)):
  p=a[0,0];assert p>0 and type(p)==int
  num=a[1:,1:]*p-np.outer(a[1:,0],a[0,1:])
  assert not np.any(num%prev)
  a=num//prev;prev=p
def verify():
 for k in range(2,6):
  for S in combinations(range(6),k):
   assert any(0<sum(abs(i-j)==1 for j in S)<k for i in range(6)if i not in S)
 for m in range(1<<15):
  if m.bit_count()!=5:continue
  N=[{j for j in range(6) if j!=i and bit(i,j)&m}for i in range(6)]
  v={0}
  for _ in N:v=v.union(*(N[i]for i in v))
  assert (m in P)==(len(v)==6 and sorted(map(len,N))==[1,1,2,2,2,2])
 assert all(sum(i in s for s in H)==36 for i in range(10))
 for f in (0,1):
  for d in (1,-1):
   for j in range(5):
    p=[5*((i//5)^f)+(d*i+j)%5 for i in range(10)]
    assert sorted(p)==list(range(10))
    assert all(adj(p[i],p[k])==adj(i,k)for i,k in edges(10))
 A=-50*np.array([[sum(i in h and j in h for h in H) if i!=j else 0 for j in range(10)]for i in range(10)],dtype=object)
 I=np.eye(10,dtype=int).astype(object)
 E=I[1:]-I[0]
 pd(E@(A-209*I)@E.T)
 assert all(sum(r)==0 for r in Z)
 assert np.array_equal(np.array(Z,dtype=object)@A,209*6000*(10*I-1))
 assert Q(row[0],60000)<Q('.57')**2
 assert Q(6*5*4*3*2*60,10**6-10)==Q(480,11111)
 for b in range(1024):
  assert sum(all(i==j or adj(i,j)==(b>>j&1) for j in range(10))for i in range(10))<=1
 print('PASS 60 paths, prime property, symmetries, 1024 codes, metric and inverse')
if __name__=='__main__':verify()
