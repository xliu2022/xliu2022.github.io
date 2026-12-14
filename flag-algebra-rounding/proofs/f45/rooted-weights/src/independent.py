"""Independent labeled-array checks for every five-mark charge and every 27-bit orbit."""
from itertools import combinations, permutations
import numpy as np

def five_tests(B, labels):
    tests=np.array(list(combinations(labels,5)),dtype=np.int32)
    M=np.array(B,dtype=np.int32)
    base=sum(M[tests[:,i],tests[:,j]] << (j*(j-1)//2+i) for j in range(5) for i in range(j))
    return tests,base

def root_prices(B,marks,role_lut,prices,table):
    tests,base=five_tests(B,marks)
    positions=np.array([[marks.index(i) for i in t] for t in tests])
    values=np.r_[prices,0]
    want=table@np.array(prices,dtype=np.int64)
    for first in range(0,32768,128):
        words=np.arange(first,first+128,dtype=np.int32)[:,None]
        suffix=sum(((words>>positions[:,i])&1)<<(10+i) for i in range(5))
        v=values[role_lut[base+suffix]].sum(axis=1)
        assert np.array_equal(v,want[first:first+128])

def fractions(B, family, cap):
    # Reconstruct the forbidden isomorphism classes using six-vertex adjacency arrays.
    lut=np.zeros(32768,dtype=bool)
    weights=2**np.arange(15)
    for edges in family.values():
        adj=np.zeros((6,6),dtype=int)
        for i,j in edges:adj[i,j]=adj[j,i]=1
        for p in permutations(range(6)):
            lut[sum(weights[j*(j-1)//2+i]*adj[p[j],p[i]] for j in range(6) for i in range(j))]=True
    tests,base=five_tests(B,range(27))
    ptr=np.arange(len(tests))
    two=np.array([tests[:,j]*(tests[:,j]-1)//2+tests[:,i] for j in range(5) for i in range(j)]).T
    for s,dist,n,maximum,where in cap:
        idx=base+sum(((s>>tests[:,i])&1)<<(10+i) for i in range(5))
        hits=ptr[lut[idx]]
        assert len(hits)==n
        counts=np.bincount(two[hits].ravel(),minlength=351)
        assert counts.max()==counts[where]==maximum

def pair_prices(B,marks,labels,orbits,entries,family,X):
    # In this encoding the two probes occupy positions 0 and 1 instead of 4 and 5.
    def bit(i,j):
        return 1<<(max(i,j)*(max(i,j)-1)//2+min(i,j))
    weighted=np.zeros(32768,dtype=np.int64)
    seen={}
    for (key,i,j,_),price in zip(orbits,X):
        for p in permutations(range(6)):
            if {p[i],p[j]}!={0,1}:continue
            m=sum(bit(p[a],p[b]) for a,b in family[key])
            assert m not in seen or seen[m]==price
            seen[m]=price;weighted[m]=price
    tests=np.array(list(combinations(range(15),4)),dtype=np.int32)
    template=np.array(B);vertices=np.array(marks)[tests]
    pattern=sum(template[vertices[:,i],vertices[:,j]]*bit(i+2,j+2) for i in range(4) for j in range(i+1,4))
    root={}
    for s in labels:
        root[s]=sum(((s>>tests[:,i])&1)*bit(0,i+2) for i in range(4))
    for s,t,k,cnt in entries:
        i=labels[s];j=labels[t]
        value=B[i][j] if max(i,j)<27 else int(max(i,j)==28)
        assert int(weighted[pattern+root[s]+2*root[t]+(1-value)].sum())==int(cnt@np.array(X,dtype=np.int64))
