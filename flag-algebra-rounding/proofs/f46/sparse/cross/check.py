"""Generate all independent splitting columns and check laws, using integer arithmetic."""
from itertools import combinations as C, permutations as P
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import numpy as np,sys,os
if not __debug__:raise RuntimeError('Assertions required')
home=Path(__file__).resolve().parent
old=home.parents[1]/'ordinary'
def pairs(n):return [(i,j)for j in range(n)for i in range(j)]
def bit(i,j):return 1<<(comb(max(i,j),2)+min(i,j))
def catalog(n):
 tab=np.full(1<<comb(n,2),-1,np.int32)
 reps=[];perm=np.array([[bit(p[i],p[j])for i,j in pairs(n)]for p in P(range(n))])
 for g in range(len(tab)):
    if tab[g]!=-1:continue
    r=perm@np.array([(g>>i)&1 for i in range(comb(n,2))])
    assert r.min()==g and (tab[r]<0).all()
    tab[r]=len(reps);reps.append(g)
 return tab,reps
def generate():
 cat={n:catalog(n)for n in range(2,7)}
 assert [len(v[1])for v in cat.values()]==[2,4,11,34,156]
 G=(old/'flag/hosts.g6').read_bytes().split()
 assert len(G)==12346 and all(len(b)==6 and b[0]==71 for b in G)
 bits=np.array([[(b[1+i//6]-63)>>(5-i%6)&1 for b in G]for i in range(28)],dtype='i4')
 lut={e:bits[k] for k,e in enumerate(pairs(8))}
 def sub(t):return cat[len(t)][0][sum(lut[t[i],t[j]]<<k for k,(i,j)in enumerate(pairs(len(t))))]
 out={}
 for k in [2,3,4]:
    A=np.zeros((len(G),len(cat[k][1]),len(cat[8-k][1])),dtype='i2')
    for u in C(range(8),k):
        v=tuple(sorted(set(range(8))-set(u)))
        A[np.arange(len(G)),sub(u),sub(v)]+=1
    assert (A.sum((1,2))==comb(8,k)).all()
    if k==4:assert (A==A.transpose(0,2,1)).all()
    out[k]=A
 return cat,out
