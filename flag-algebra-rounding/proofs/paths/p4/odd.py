from itertools import combinations,permutations
from math import comb
import numpy as np
from numba import njit,prange,set_num_threads,get_num_threads
from pathlib import Path
import time,sys
from collections import defaultdict
base=Path(__file__).resolve().parent

def bit(i,j):return max(i,j)*(max(i,j)-1)//2+min(i,j)
def edges(u):return [bit(u[i],u[j]) for j in range(len(u))for i in range(j)]
def project(g,p):
    c=0
    for i,j in enumerate(edges(p)): c=c|(((g>>j)&1)<<i)
    return c
def table(t,with_codes=False):
    m=(9-t)//2
    z=comb(t,2)
    r0=tuple(range(t))
    u=tuple(range(t,t+m))
    raw=np.arange(1<<(comb(t+m,2)-z),dtype=np.int32)
    canon=np.minimum.reduce([project(raw<<z,r0+p)>>z for p in permutations(u)])
    codes,rank=np.unique(canon,return_inverse=True)
    rank=rank.ravel().astype(np.int32)
    d=len(codes)
    perm=list(permutations(r0))
    actions=np.array([rank[project(raw<<z,p+u)>>z] for p in perm])
    pick=np.zeros(1<<z,np.int32)
    labels=pick.copy()
    reps=[]
    auto=[]
    for c in range(1<<z):
        k,p=min((project(c,v),j)for j,v in enumerate(perm))
        if c==k:
            reps.append(c)
            auto.append(np.array([actions[j,codes] for j,v in enumerate(perm) if project(c,v)==c]))
        pick[c]=p
        labels[c]=reps.index(k)
    if with_codes:return np.array(reps),labels,pick,actions,d,auto,codes
    return np.array(reps),labels,pick,actions,d,auto
def sets(t):
    m=(9-t)//2
    T=[]
    for R in combinations(range(9),t):
        others=tuple(i for i in range(9)if i not in R)
        Z=[edges(R)]
        for a in combinations(others[1:],m-1):
            b=tuple(i for i in others[1:] if i not in a)
            Z.extend([edges(R+(others[0],)+a)[comb(t,2):],edges(R+b)[comb(t,2):]])
        T.append(Z)
    return np.array([z[0]for z in T],np.int32),np.array([z[1:]for z in T],np.int32)

@njit(cache=False,inline='always')
def proj(g,row):
    z=0
    for j in range(len(row)):z|=((g>>row[j])&1)<<j
    return z
@njit(cache=False,parallel=True)
def put(out,gs,r,e,labels,pick,actions,d):
    for i in prange(len(gs)):
        g=gs[i]
        h=0
        for k in range(len(r)):
            a=proj(g,r[k])
            p=pick[a]
            base=labels[a]*d*d
            for j in range(0,e.shape[1],2):
                x=actions[p,proj(g,e[k,j])]
                y=actions[p,proj(g,e[k,j+1])]
                out[i,h]=base+min(x,y)*d+max(x,y)
                h+=1
@njit(cache=False)
def agg(out,X,weights):
    for i in range(len(X)):
        u=weights[i]
        for j in range(X.shape[1]):out[X[i,j]]+=u
