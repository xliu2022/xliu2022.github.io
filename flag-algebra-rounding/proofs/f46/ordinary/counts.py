from itertools import combinations,permutations
from pathlib import Path
import os,sys,numpy as np
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home/'flag'))
import seeds
def graph(T,n=6):
 m=np.zeros(1<<(n*(n-1)//2),np.int32)
 for p in permutations(range(n)):
    m[sum(seeds.bit(p[int(i)],p[int(j)])for i,j in T.split())]=1
 return m
def sub(U,s):
 return sum(((U&seeds.bit(s[i],s[j]))!=0).astype('i4')<<(j*(j-1)//2+i)for j in range(len(s)) for i in range(j))
def counts():
 U=seeds.hosts()
 Q=graph('01 02 04 05 13 15 45')
 assert np.array_equal(Q,graph('03 04 14 05 15 25 45'))
 F=graph('01 02 03 13 15 45')
 H=graph('01 12 23 34 45')
 v=sum(np.stack([T[sub(U,s)]for T in [F,Q,H]],axis=1) for s in combinations(range(8),6))
 inds={sum(seeds.bit(i,j)for i,j in zip(p,p[1:]))for p in permutations(range(8))}
 p8=np.array([int(x in inds)for x in U]);assert sum(p8)==1
 return np.c_[v,28*p8]
