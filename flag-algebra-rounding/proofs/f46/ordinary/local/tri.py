from itertools import combinations as C, combinations_with_replacement as MC,permutations
from collections import Counter
from fractions import Fraction as Q
from math import comb,factorial,prod
if not __debug__:raise RuntimeError("Assertions required")
V=list(C(range(8),2))
M=[[i!=j and bool(set(i)&set(j)) for j in V] for i in V]
F=[(0,1),(0,2),(0,3),(1,3),(1,5),(4,5)]
edges=[(i,j)for j in range(6)for i in range(j)]
def graph(p):return sum(1<<edges.index(tuple(sorted((p[i],p[j])))) for i,j in F)
valid=sorted({graph(p) for p in permutations(range(6))})
assert len(valid)==720
def C3(x):
 return tuple(map(int,(x[0]==x[1],x[0]==x[2],x[1]==x[2],M[x[0]][x[1]],M[x[0]][x[2]],M[x[1]][x[2]])))
def reps():
 out={}
 for t in [0,1,2]:
  for u in range(28):
   for v in range(28):
    z=(t,u,v)
    k=C3(z)+(int(bool(set(V[t])&set(V[u])&set(V[v]))),)
    out[k]=z
 return out
masks={}
def possible(mask,g):
 if mask not in masks:masks[mask]={a&~mask for a in valid}
 return int(g&~mask in masks[mask])
