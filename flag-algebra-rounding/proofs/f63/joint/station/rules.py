"""Compute canonical three-anchor rewirings equal on the candidate template."""
from itertools import product,permutations
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
def adj(i,j):
    return int(i!=j and (i//5==j//5 or i%5==j%5))
def tag(s):
    i,j,k=s
    return adj(i,j)+2*adj(i,k)+4*adj(j,k)
def canonical(t,r):
    def case(p):
        return sum(1<<sum(((j>>k)&1)<<i for i,k in enumerate(p)) for j in range(8) if (r>>j)&1)
    return min(case(p)for p in permutations(range(3))if tagbits(t,p)==t)
def tagbits(t,p):
    i,j,k=p
    def e(a,b):return (t>>(a+b-1))&1
    return e(i,j)+2*e(i,k)+4*e(j,k)
def rules():
    active=[0,1,2,3,4,6,7,8,9]
    eq=[];allrules=[]
    links={tuple(adj(x,j)for j in active) for x in active}
    for d,t in enumerate((0,1,3,7)):
        rows={tuple(sum(adj(i,x)<<k for k,i in enumerate(S)) for x in active) for S in product(active,repeat=3) if tag(S)==t}
        assert len(rows)
        for r in range(256):
            if canonical(t,r)!=r:continue
            allrules.append((d,r))
            if all(tuple((r>>z)&1 for z in row)in links for row in rows):eq.append((d,r))
    return eq,allrules
def make(y,labels):
    ys=y[:,182:].reshape(-1,4,256)
    # compare the new link with copying the first anchor.
    return np.stack([ys[:,t,170]-ys[:,t,r]for t,r in labels],axis=1).astype('i4')
