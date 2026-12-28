"""Cross-check the maximizing host by trying every eight-root labelling.
No extension table, canonical labelling search, or orbit-size formula is used
to compute the average once the list of eight-root representatives is fixed.
"""
import numpy as np
from fractions import Fraction
from itertools import combinations, permutations

def average(mask,reps,H,den):
    perm=np.array(list(permutations(range(8))),np.int32)
    edges=[(i,j)for j in range(8) for i in range(j)]
    bits=np.array([1<<i for i in range(8)],np.int64)
    E=np.zeros((10,10),np.int64)
    for j in range(10):
        for i in range(j):E[i,j]=E[j,i]=(mask>>(j*(j-1)//2+i))&1
    total=Fraction()
    assert (np.diff(reps)>0).all()
    for a,b in combinations(range(10),2):
        labels=np.array([k for k in range(10) if k!=a and k!=b])[perm]
        code=np.zeros(len(labels),np.int64)
        for i,(p,q) in enumerate(edges):
            code+=E[labels[:,p],labels[:,q]]<<i
        values=[]
        for flip in [0,1]:
            z=code^(((1<<28)-1)*flip)
            t=np.searchsorted(reps,z)
            ok=np.flatnonzero(reps[t.clip(0,len(reps)-1)]==z)
            for j in ok:
                x=int(((E[a,labels[j]]^flip)*bits).sum())
                y=int(((E[b,labels[j]]^flip)*bits).sum())
                Q=H[t[j]]
                values.append(sum(int(r[x])*int(r[y])for r in Q))
        assert len(values)>0
        total+=Fraction(sum(values),len(values))
    return total/(45*den**2)
