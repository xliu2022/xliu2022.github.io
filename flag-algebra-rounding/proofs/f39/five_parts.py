"""Enumerate all ordered colourings; edges with both ends outside are unrestricted."""
from collections import Counter
from itertools import combinations,product
from math import comb
from fractions import Fraction as Q
import json
from detectors import F, bit, orbit

H=orbit(5,[(0,1),(0,2),(1,2),(0,3),(0,4),(3,4)])
def connected(i,j):
    return i<4 and j<4 and (i==j or i//2!=j//2)

def masks(parts):
    all_edges=[(i,j) for j in range(len(parts)) for i in range(j)]
    fixed=sum(bit(i,j) for i,j in all_edges if parts[i]!=4 or parts[j]!=4)
    template=sum(bit(i,j) for i,j in all_edges if connected(parts[i],parts[j]))
    return fixed,template

def check():
    hs=Counter();ds=Counter();minimal={};two=Counter();total=0
    pairs={bit(i,j):{i,j} for j in range(6) for i in range(j)}
    for parts in product(range(5),repeat=6):
        fixed,template=masks(parts);k=parts.count(4);dist=[]
        for target in F:
            err=(target^template)&fixed
            d=err.bit_count()
            ds[d]+=1;dist.append(d)
            if d==2:
                u=err&-err;v=err^u
                typ='incident' if (pairs[u]&pairs[v]) else 'disjoint'
                two[(k,typ)]+=1
        minimal[k]=min(minimal.get(k,15),min(dist))
        hs[min(dist)]+=1;total+=1
    assert ds[1]==0 and total==5**6 and sum(ds.values())==total*len(F)
    # Conditional probability polynomials for two core roots. Coefficients from all ordered tails.
    assert all(shape=='incident' for (k,shape) in two)
    assert minimal[0]>=3
    pair_rows={}
    for i in range(4):
        for j in range(i,4):
            coef=Counter()
            for tail in product(range(4),repeat=3):
                _,g=masks((i,j)+tail)
                gain=int(g in H)-int((g^1) in H)
                assert gain in (0,1)
                if gain:coef[tuple(sorted(tail))]+=1
            opp=lambda u:u^1
            if i==j:
                expected={tuple(sorted((opp(i),opp(i),x))):3 for x in range(4) if x//2!=i//2}
            elif i//2==j//2:
                expected={tuple(sorted((i,j,x))):6 for x in range(4) if x//2!=i//2}
            else:
                expected={tuple(sorted((i,opp(i),opp(i)))):3,tuple(sorted((j,opp(j),opp(j)))):3}
            assert coef==expected
            pair_rows[f'{i}{j}']={''.join(map(str,k)):v for k,v in coef.items()}
    return dict(colour_assignments=total,labelled_targets=len(F),distance_distribution=dict(ds),
                distance_two_by_outside_and_shape={f'{k}/{s}':v for (k,s),v in sorted(two.items())},
                minimum_by_outside_count=minimal,minimum_distance_histogram=dict(hs),
                butterfly_pair_coefficients=pair_rows)

if __name__=='__main__':
    print(json.dumps(check(),indent=2,sort_keys=True))
