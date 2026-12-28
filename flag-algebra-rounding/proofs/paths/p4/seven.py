"""Incidence from nine-vertex graphs to automorphism-averaged 7-root flags."""
import sys, itertools as it
from pathlib import Path
from time import perf_counter
import numpy as np
import numba
from numba import njit
base=Path(__file__).resolve().parent

from nine import extend


def bit(i,j):return max(i,j)*(max(i,j)-1)//2+min(i,j)
def tables(with_graphs=False):
    G=np.array([0],np.int64)
    for i in range(1,7):
        a=extend(G,i)
        G=np.unique(a[a>=0])
    assert len(G)==1044
    gs=G.astype(np.int32)
    P=list(it.permutations(range(7)))
    edges=np.array([[bit(p[i],p[j]) for j in range(7) for i in range(j)] for p in P],np.int32)
    w=np.arange(128)
    # c' indexed by reordered roots p[i]. To transform c' back, sum bit i at p[i].
    inv=np.array([sum(((w>>i)&1)<<p[i] for i in range(7)) for p in P],np.int32)
    ids,perm,autos=maps(gs,edges)
    assert ids.min()>=0 and perm.min()>=0
    idx,sz=automorphisms(inv,autos)
    assert sz.min()>0
    if with_graphs:return ids,perm,inv,idx,sz,G
    return ids,perm,inv,idx,sz

@njit(cache=False)
def maps(gs,edges):
    ids=np.full(1<<21,-1,np.int32)
    perm=np.full(1<<21,-1,np.int32)
    autos=np.zeros((len(gs),len(edges)),np.uint8)
    for v,g in enumerate(gs):
        for r,qs in enumerate(edges):
            h=0
            for k in range(len(qs)):h+=((g>>qs[k])&1)<<k
            ids[h]=v
            perm[h]=r
            autos[v,r]=(h==g)
    return ids,perm,autos

@njit(cache=False)
def automorphisms(inv,autos):
    num=0
    M=np.empty((len(autos),128,128),np.int32)
    sz=np.zeros((len(autos)*8192+len(autos)*128),np.int32)
    for h,au in enumerate(autos):
        ps=np.where(au)[0]
        for i in range(128):
            for j in range(128):
                k,l=min(i,j),max(i,j)
                for r in ps:
                    a=inv[r,i]
                    b=inv[r,j]
                    x,y=min(a,b),max(a,b)
                    if x<k or (x==k and y<l):k=x;l=y
                if k==i and l==j:
                    M[h,i,j]=num
                    num+=1
                else: M[h,i,j]=M[h,k,l]
                sz[M[h,i,j]]+=1
    return M,sz[:num].copy()

@njit(cache=False,parallel=True)
def incidence(G9,edges,ids,perm,inv,M):
    D=np.empty((len(G9),len(edges)),np.int32)
    for q in numba.prange(len(G9)):
        g=G9[q]
        for r,e in enumerate(edges):
            h=0;a=0;b=0
            for i in range(21):h+=((g>>e[i])&1)<<i
            for i in range(7):
                a+=((g>>e[21+i])&1)<<i
                b+=((g>>e[28+i])&1)<<i
            v=ids[h]
            p=perm[h]
            D[q,r]=M[v,inv[p,a],inv[p,b]]
    return D

@njit(cache=False)
def fill(weights,D,size):
    z=np.zeros(size,np.float64)
    for i in range(len(weights)):
        for j in D[i]:z[j]+=weights[i]
    return z

@njit(cache=False)
def evaluate(sig,D):
    z=np.zeros(len(D),np.float64)
    for i in range(len(z)):
        for j in D[i]:z[i]+=sig[j]
    return z
@njit(cache=False)
def reduce(M,T,size):
    z=np.zeros(size,np.float64)
    for i in range(len(M)):
        for k in range(128):
            for j in range(128):z[M[i,k,j]]+=T[i,k,j]
    return z

def data(G9):
    ids,perm,inv,M,sz=tables()
    print('orbits',sz.shape,flush=True)

    edges=[]
    for a,b in it.combinations(range(9),2):
        p=[v for v in range(9) if v not in [a,b]]
        edges.append([bit(p[i],p[j]) for j in range(7) for i in range(j)]+[bit(i,j) for i in (a,b) for j in p])
    D=incidence(G9,np.array(edges,np.int32),ids,perm,inv,M)
    assert D.min()==0 and D.max()==len(sz)-1
    return D,M,sz
