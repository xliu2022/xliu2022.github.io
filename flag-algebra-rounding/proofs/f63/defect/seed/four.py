"""Six-point statistics from four marked vertices, in canonical mask order."""
from itertools import combinations, permutations, product
from functools import lru_cache
import numpy as np
if not __debug__: raise RuntimeError('enable assertions')
def bit(i,j):
    if j<i:i,j=j,i
    assert i<j
    return 1<<(j*(j-1)//2+i)
def adj(i,j):
    return i!=j and (i//5==j//5 or i%5==j%5)
def mask(v):
    return sum(bit(i,j) for i,j in combinations(range(len(v)),2) if adj(v[i],v[j]))
def sub(G,v):
    return sum(bit(i,j)*((G&bit(v[i],v[j]))!=0) for i,j in combinations(range(len(v)),2))
def words(v):
    return tuple(sum(int(adj(i,x))<<j for j,x in enumerate(v))for i in range(10))
roots=([0,1,2,3],[0,1,2,8],[0,1,7,8])
def rules():
    table={}
    for j,R in enumerate(roots):
        for S in permutations(R):
            m=mask(S); codes=words(S)
            assert len(set(codes))==10
            lookup={v:k for k,v in enumerate(codes)}
            cost=np.ones((16,16,2),dtype='int64')
            for a,b in product(lookup,repeat=2):
                val=int(adj(lookup[a],lookup[b]))
                cost[a,b,val]=0; cost[a,b,1-val]=2
            if m in table:
                assert table[m][0]==j and np.array_equal(table[m][1],cost)
            else:table[m]=(j,cost)
    assert len(table)==8
    # This also covers roots with repeated labels and every possible 6-tuple.
    counts=np.zeros(3,dtype='int64')
    for S in product(range(10),repeat=4):
        m=mask(S)
        if m in table:
            j,cost=table[m]
            counts[j]+=1
            codes=words(S)
            assert len(set(codes))==10
            for a,b in product(range(10),repeat=2):
                assert cost[codes[a],codes[b],int(adj(a,b))]==0
    assert tuple(counts)==(240,960,720)
    return table
@lru_cache(None)
def hosts():
    G=np.arange(1<<15,dtype='int64'); least=G.copy()
    for p in permutations(range(6)):least=np.minimum(least,sub(G,p))
    H=np.unique(least); assert len(H)==156
    return H, np.searchsorted(H,least)
