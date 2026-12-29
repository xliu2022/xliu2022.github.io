import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'six'/'repair'))
from scout import *
from itertools import permutations
def e(i,j):return int((min(i,j),max(i,j)) in F)
for a in [0,1]:
 T={};classes={}
 for i,j in permutations(range(6),2):
  if e(i,j)!=a:continue
  v=sorted((e(i,k)+2*e(j,k),k) for k in range(6) if k not in (i,j))
  t=tuple(x for x,y in v)
  c=36
  for q in set(t):
   S=[y for x,y in v if x==q]
   if len(S)==3:
    assert sum(e(i,j) for i,j in combinations(S,2))==2
    c=min(c,27)
   if any(0<sum(e(i,j)for i in S)<len(S) for x,j in v if x!=q and t.count(x)==1):c=min(c,16 if len(S)==3 else 18)
  canonical=min(tuple(e(f[k],f[l]) for k,l in combinations(range(4),2)) for f in permutations([y for x,y in v]) if tuple(e(i,k)+2*e(j,k)for k in f)==t)
  classes.setdefault(t,set()).add(canonical)
  T[t]=max(T.get(t,0),c)
 print(T)
 assert all(c==36 or len(classes[t])==1 for t,c in T.items())
 from math import comb
 n=72
 maps={t:tuple(t.count(j)for j in range(4))for t in T}
 v={t:[[comb(u,k) for u in range(n+1)]for k in m] for t,m in maps.items()}
 val=max(sum(c*v[t][0][i]*v[t][1][j]*v[t][2][k]*v[t][3][n-i-j-k] for t,c in T.items())for i in range(n+1)for j in range(n-i+1)for k in range(n-i-j+1))
 print(val,36*comb(n,4),val/(36*comb(n,4)))
 assert 2*val<36*comb(n,4)
