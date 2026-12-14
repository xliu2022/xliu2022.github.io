"""Check constant root rates against F26 for all sizes in the coarse mass ball."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial, prod
from pathlib import Path
import json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'local'))
from root_polynomials import upper_sqrt
L=F(480,11111)


def tensor_bound(t,den):
    n=t.ndim
    b=F(int(t.sum()),den*10**n)
    norms=[]
    for k in range(1,n+1):
        a=t.sum(axis=tuple(range(k,n)),dtype='int64')
        m=a
        for i in range(k):
            m=10*m-m.sum(axis=i,keepdims=True)
        bound=int(np.max(np.abs(a)))*int(np.max(np.abs(m)))*a.size
        assert bound<2**63
        z=int(np.sum(m*a))
        assert z>=0
        norms.append(F(z*comb(n,k)**2,10**k*(den*10**(n-k))**2))
    return b,norms


def controls():
    mats=np.zeros((6,)+(10,)*5,dtype=np.int64)
    for n,k,w in json.loads((HERE/'root-polynomial.json').read_text()):
        colors=tuple(i for i in range(10) for _ in range(n[i]))
        for inds in set(permutations(colors)):
            mult=factorial(5)//prod(factorial(h) for h in n)
            assert w%mult==0
            mats[(sum(k),)+inds]+=w//mult
    profile=[tensor_bound(a,comb(5,k)) for k,a in enumerate(mats)]
    assert all(z[0]==0 for c,z in profile)
    costs=defaultdict(lambda:np.zeros((4,10,10,10),dtype=np.int64))
    for line in (HERE/'charges.tsv').read_text().splitlines():
        a,b,i,j,k,mask,u,_,_,_=map(int,line.split())
        if (a,b) not in ((0,1),(0,7)):continue
        perms=set(permutations((i,j,k)))
        assert u%len(perms)==0
        for c in perms:costs[a,b,mask&3][((mask>>2).bit_count(),)+c]+=u//len(perms)
    result=[[tensor_bound(mat,60*comb(3,i)) for i,mat in enumerate(rows)] for rows in costs.values()]
    return profile,result


def upper_coeffs(rows,s):
    return [c+sum(upper_sqrt(z*s**i) for i,z in enumerate(ns,1)) for c,ns in rows]


def elevate(a):
    n=len(a)-1
    return [F(k,n+1)*(a[k-1] if k else 0)+(1-F(k,n+1))*(a[k] if k<=n else 0) for k in range(n+2)]


def subdivide(a,depth):
    if not depth:return max(a)
    levels=[a]
    for _ in range(len(a)-1):levels.append([(x+y)/2 for x,y in zip(levels[-1],levels[-1][1:])])
    return max(subdivide([v[0] for v in levels],depth-1),subdivide([v[-1] for v in reversed(levels)],depth-1))


def run():
    vals,loss=controls();worst=0;bounds=[]
    for low in range(0,647,20):
        s=F(min(647,low+20),10**6);e=F(647-low,10**6)
        a=upper_coeffs(vals,s);mx=0
        for z in loss:
            d=elevate(elevate(upper_coeffs(z,s)))
            mx=max(mx,subdivide([x+20*e*y+60*e*e for x,y in zip(a,d)],4))
        worst=max(worst,mx);bounds.append([low,str(mx)])
    return dict(root_F_upper=str(worst),margin=str(L-worst),all_bands=bounds,
                neighborhood_L1_radius=str((L-worst)/5))
if __name__=='__main__':
    r=run();print(*(float(F(r[k])) for k in ('root_F_upper','margin','neighborhood_L1_radius')))
    (HERE/'uniform.json').write_text(json.dumps(r,indent=2)+'\n')
