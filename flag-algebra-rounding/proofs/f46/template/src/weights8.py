"""Coefficient-by-coefficient audit.  Python integers and NumPy object arrays.
All flags are supplied explicitly.  No search tables, SDP solver, or Sage.
"""
from itertools import combinations as C, permutations, product
from math import factorial,prod,comb
from collections import Counter,defaultdict
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import numpy as np
import gzip,json,sys
if not __debug__:raise RuntimeError("Keep assertions enabled")
def symbols(t):
 return sorted(set(x for e in t for x in e))
def normal(t):
 return tuple(sorted((min(e),max(e)) for e in t))
def nv(t):
 return 1+max(max(e) for e in t) if t else 0

# Classify a multigraph by its vertex degrees and neighbours' degrees, then
# try every colour-preserving ordering within each connected component.
@lru_cache(None)
def form(t):
 adj=defaultdict(list)
 for x,y in t:
  assert x<y
  adj[x].append(y);adj[y].append(x)
 todo=set(adj)
 data=[]
 while todo:
  cc={todo.pop()}
  while True:
   new=set().union(*(adj[i] for i in cc))-cc
   if not new:break
   cc.update(new)
  todo-=cc
  classes=defaultdict(list)
  for i in cc:
   classes[tuple(sorted(len(adj[j]) for j in adj[i]))].append(i)
  edges=[(i,j) for i in cc for j in adj[i] if i<j]
  best=None;aut=0
  for order in product(*(permutations(classes[key]) for key in sorted(classes))):
   inv={x:i for i,x in enumerate(sum(order,()))}
   m=normal((inv[i],inv[j]) for i,j in edges)
   if best is None or m<best:aut=0;best=m
   aut+=m==best
  data.append((best,aut))
 t2=[];a=prod(factorial(n) for n in Counter(data).values());k=0
 for m,u in sorted(data):
  t2.extend((k+i,k+j) for i,j in m)
  a*=u;k+=nv(m)
 return tuple(t2),a
def key(p):return form(normal(p))[0]
def alltypes(n):
 d={()}
 for s in range(8):
  d={key(m+(e,)) for m in d for e in C(range(min(n,nv(m)+2)),2)}
 return d

F={frozenset(tuple(sorted((p[int(s[0])],p[int(s[1])]))) for s in '01 02 03 13 15 45'.split()) for p in permutations(range(6))}
def score(m):
 # Multiply by the square of the sum of all weights.
 num=0
 for i,j in C(range(8),2):
  t=m[:i]+m[i+1:j]+m[j+1:]
  if len(set(t))<2:continue
  num+=38400
  if len(set(t))==6 and frozenset((a,b) for a,b in C(range(6),2) if set(t[a])&set(t[b])) in F:
   num-=637421
 return Q(num*1440,637421*form(m)[1]*prod(factorial(r) for r in Counter(m).values()))
def positive(G):
 # Locate a useful congruence with floating point, check the result over Z.
 # The strictly diagonally dominant positive matrix proves nonsingularity
 # of the congruence too. The floating point result has no evidentiary role.
 H=G.astype(float)
 L=np.linalg.cholesky(H/H.diagonal().max())
 U=np.rint(2**38*np.linalg.inv(L))
 assert np.isfinite(U).all()
 U=np.array([[int(e) for e in r] for r in U],dtype=object)
 V=U@G@U.T
 assert all(2*V[i,i]>sum(map(abs,row)) for i,row in enumerate(V))
