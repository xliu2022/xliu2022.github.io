"""Generate masks for all graphs up to isomorphism and all vertex deletions."""
import numpy as np
from numba import njit,prange, get_num_threads,set_num_threads
from pathlib import Path


@njit(cache=False)
def pop(u):
    n=0
    while u:
        u&=u-1
        n+=1
    return n
@njit(cache=False)
def canonical(rows,n):
    deg=np.empty(9,np.int64)
    order=np.arange(n)
    colors=np.empty(9,np.int64)
    for i in range(n): deg[i]=pop(rows[i])
    for i in range(n):
        # Sort first by degree and then by sorted neighbour degrees
        # More small-degree neighbours precede fewer at equal degree.
        c=deg[i]<<36
        for j in range(n):
            if (rows[i]>>j)&1:c-=1<<(4*(8-deg[j]))
        colors[i]=c
        q=i
        while q and colors[order[q-1]]>c:
            order[q]=order[q-1];q-=1
        order[q]=i
    best=1<<40
    while True:
        h=0
        for j in range(n-1,0,-1):
            a=rows[order[j]]
            for i in range(j-1,-1,-1):
                h=(h<<1)+((a>>order[i])&1)
        if h<best:best=h
        end=n
        while end>0:
            start=end-1
            while start and colors[order[start-1]]==colors[order[end-1]]:start-=1
            i=end-2
            while i>=start and order[i]>order[i+1]:i-=1
            if i>=start:
                j=end-1
                while order[j]<order[i]:j-=1
                order[j],order[i]=order[i],order[j]
            l=max(i+1,start);r=end-1
            while l<r:
                order[l],order[r]=order[r],order[l];l+=1;r-=1
            if i>=start:break
            end=start
        if end==0:return best

@njit(cache=False)
def rows_of(g,n):
    a=np.zeros(9,np.int64)
    for j in range(n):
        for i in range(j):
            if (g>>(j*(j-1)//2+i))&1:
                a[i]|=1<<j;a[j]|=1<<i
    return a
@njit(cache=False,parallel=True)
def extend(prev,n):
    cand=np.full((len(prev),1<<n),-1,np.int64)
    for q in prange(len(prev)):
        a=rows_of(prev[q],n)
        d=-1;mask=0
        for i in range(n):
            k=pop(a[i])
            if k>d:d=k;mask=0
            if k==d:mask|=1<<i
        b=a.copy()
        for u in range(1<<n):
            if pop(u)<d+int((u&mask)!=0):continue
            for i in range(n):b[i]=a[i]|(((u>>i)&1)<<n)
            b[n]=u
            cand[q,u]=canonical(b,n+1)
    return cand

def generate():
    g=np.array([0],np.int64)
    for n in range(1,10):
        if n>1:
            a=extend(g,n-1)
            prev=g
            g=np.unique(a[a>=0])
        assert len(g)==(0,1,2,4,11,34,156,1044,12346,274668)[n]
    return g
