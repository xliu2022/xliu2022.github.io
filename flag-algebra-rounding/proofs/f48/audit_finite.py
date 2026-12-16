"""Alternative finite checks by orbit-free sampling and degree tests only."""
from itertools import combinations,combinations_with_replacement,product
from math import comb,factorial,prod
from fractions import Fraction as Q
from collections import Counter
if not __debug__:raise RuntimeError("assertions required")
V=range(12)
def adj(i,j):return int(i//6==j//6 and i!=j)
def ok(G):
 d=[sum(a) for a in G]
 leaves=[v for v,r in enumerate(d) if r==1]
 return sorted(d)==[1,1,2,2,3,3] and G[leaves[0]][leaves[1]]
def multiplicity(t):
 return factorial(len(t))//prod(factorial(v) for v in Counter(t).values())
def check():
 code=[0]*4096;parts=Counter()
 for t in combinations_with_replacement(V,5):
  M=[[adj(i,j) for j in t] for i in t]
  for e in product(range(2),repeat=5):
   G=[row+[u] for row,u in zip(M,e)]+[list(e)+[0]]
   if not ok(G):continue
   assert all(i==j or t[i]!=t[j] or e[i]==e[j] for i in range(5) for j in range(5))
   a=dict(zip(t,e))
   missing=sorted(set(V)-set(a))
   m=sum(w<<j for j,w in a.items());w=multiplicity(t)
   parts[(tuple(missing),m)]+=w
 for (missing,m),w in parts.items():
  masks=[m]
  for i in missing:masks=masks+[z+(1<<i) for z in masks]
  for v in masks:code[v]+=w
 expected={sum(adj(i,j)<<j for j in V) for i in V}
 assert {i for i,v in enumerate(code) if v==54000}==expected
 assert max(v for i,v in enumerate(code) if i not in expected)==48600
 assert min(bin(i^j).count('1') for i,j in combinations(expected,2))==2
 for i,target in zip([0,1,6],[(3600,1620),(4320,2160),(4800,0)]):
  tot=[0,0]
  for t in combinations_with_replacement(V,4):
   s=(0,i)+t;G=[[adj(u,v) for u in s] for v in s]
   for c in [0,1]:
    tot[c]+=int(ok(G))*multiplicity(t)
    G[0][1]^=1;G[1][0]^=1
  assert tuple(tot)==target
 print('Alternative finite checks: degree test, all insertion rules and three pair types OK.')
def counts(n):
 a,r=divmod(n,6)
 # Direct choice of how many cells of each size are represented.
 edge=comb(n,2)-r*comb(a+1,2)-(6-r)*comb(a,2)
 diamond=sum(group*comb(size,2)*(edge-size*(n-size)) for group,size in [(r,a+1),(6-r,a)])
 return edge,diamond
def val(n,m):
 a,b=counts(m);c,d=counts(n-m);return a*d+b*c
def compare():
 best=10**20
 for n0 in range(12):
  for u in range(1,6):
   w=[]
   for k in range(1,8):
    n=12*k+n0
    w.append(val(n,n//2)-val(n,n//2-u))
   b=[sum((-1)**(j-i)*comb(j,i)*w[i] for i in range(j+1)) for j in range(7)]
   assert b[5:]==[0,0] and b[4]>0
   best=min(best,b[4])
 assert best==480
 print('Alternative finite checks: 60 residue comparisons and largest-degree signs OK.')
check();compare()
