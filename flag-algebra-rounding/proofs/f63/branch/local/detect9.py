from itertools import combinations as choose, permutations as perm, combinations_with_replacement as repeat
from math import comb
from fractions import Fraction as Q
import numpy as np
def b(i,j):
    if i>j:i,j=j,i
    assert i<j
    return 1<<(j*(j-1)//2+i)
def template(i,j):return (i//5==j//5)^(i%5==j%5)
def root(v):return sum(b(i,j)for i,j in choose(range(len(v)),2) if template(v[i],v[j]))
def sub(g,p):return sum(b(i,j)*((g&b(p[i],p[j]))!=0)for i,j in choose(range(len(p)),2))
def orbit(g,m):return set(sub(g,p) for p in perm(range(m)))
def detectors():
    a={15:orbit(15,5),255:orbit(255,5)}
    t=sum(b(i,j)for i,j in choose(range(6),2) if i//3==j//3)
    a[6]=orbit(t,6)
    for m in (5,6):
        possible={root(v)for v in repeat(range(10),m)}
        assert all(g.isdisjoint(possible) for k,g in a.items()if (k==6)==(m==6))
    return a
def counts():
    T=(0,1,2,3,5,6,7)
    G=root(T); assert G==18559+(4<<15)+(3<<19)
    lookup=np.full((1<<21,),-1,'i4')
    tags=[]
    for p in perm(T):
        k=root(p)
        if lookup[k]!=-1:continue
        lookup[k]=len(tags)
        row=np.full(128,10,'i4')
        for i in range(10):
            a=sum(template(i,v)<<j for j,v in enumerate(p));assert row[a]==10
            row[a]=i
        tags.append(row)
    assert len(tags)==840
    tags=np.stack(tags)
    grid=np.array([[template(i,j)for i in range(11)]for j in range(11)],dtype=bool)
    graphs=G+(np.arange(32768,dtype='i8')<<21)
    cost=np.zeros(len(graphs),'i8')
    def code(g,v,rr):return sum(((g&b(v,k))!=0).astype('i4')<<h for h,k in enumerate(rr))
    for i,j in choose(range(9),2):
        rr=[v for v in range(9) if v not in (i,j)]
        k=lookup[sub(graphs,rr)]
        ids=np.flatnonzero(k>=0)
        U=graphs[ids]
        x=tags[k[ids],code(U,i,rr)]
        y=tags[k[ids],code(U,j,rr)]
        cost[ids]+=np.where((x==10)|(y==10),1,2*(grid[x,y]!=((U&b(i,j))!=0)))
    C=[]
    for d,patterns in detectors().items():
        m=6 if d==6 else 5
        lookup=np.zeros(1<<comb(m,2),dtype='i8')
        lookup[list(patterns)]=1
        cnt=sum(lookup[sub(graphs,v)] for v in choose(range(9),m))
        C.append(cnt)
    return cost,np.column_stack(C)
