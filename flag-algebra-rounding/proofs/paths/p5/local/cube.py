"""Exact finite check for the local Johnson theorem. Uses NumPy only."""
from itertools import combinations, permutations
import numpy as np
V=range(20)
T=list(map(set,combinations(range(6),3)))
A=[[int(len(x&y)==2) for y in T] for x in T]
R=[sum(b<<j for j,b in enumerate(row)) for row in A]
D=1<<20
def paths_by_mask():
 # Tally induced P5's through one new vertex, one count per path.
 # Walsh transform the truth table on each 4-set, then invert simultaneously.
 paths=set()
 for p in permutations(range(5)):
  paths.add(frozenset(tuple(sorted(e)) for e in zip(p,p[1:])))
 assert len(paths)==60
 F=np.zeros(D,np.int64)
 E={}
 for g in paths:
  edges=frozenset((i,j) for i,j in g if j<4)
  E.setdefault(edges,[]).append(sum(1<<i for i,j in g if j==4))
 for X in combinations(V,4):
  edges=frozenset((i,j) for i,j in combinations(range(4),2) if A[X[i]][X[j]])
  if edges not in E:continue
  for t in range(16):
   k=sum(1<<x for i,x in enumerate(X) if (t>>i)&1)
   F[k]+=sum((-1)**((t&s).bit_count()) for s in E[edges])
 for i in V:
  y=F.reshape((-1,2,1<<i))
  z=y[:,0,:].copy()
  y[:,0,:]+=y[:,1,:]
  y[:,1,:]=z-y[:,1,:]
 assert not np.any(F%16)
 return F//16
def main():
 if not __debug__:raise RuntimeError("Run without -O")
 expected={s for i,r in enumerate(R) for s in (r,r+(1<<i))}
 d=630-paths_by_mask()
 assert len(expected)==40 and set(np.where(d==0)[0])==expected
 assert np.all((d==0)|((d>=44)&(d<=630)))
 assert min((x^y).bit_count() for i in V for j in V if i!=j for x in (R[i],R[i]+(1<<i)) for y in (R[j],R[j]+(1<<j)))==8
 assert all(sum((A[i][k]!=A[j][k]) for k in V if k not in (i,j))>=8 for i in V for j in V if i!=j)
 print("PASS. All 1048576 words, 40 standard words, distance at least 8 between rows.")
if __name__=='__main__':main()
