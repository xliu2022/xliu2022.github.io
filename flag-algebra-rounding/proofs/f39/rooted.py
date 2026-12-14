"""Exact rooted five-colour comparison, with all possible graphs in the outside part."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, lcm, prod
from pathlib import Path
import argparse
import json
import numpy as np
from detectors import F, bit, induced


def rooted_exteriors():
    orbits=[]
    lookup=[]
    for k in range(6):
        classes=[]
        table=np.full(1<<comb(k+1,2),-1,dtype=int)
        perms=[(0,)+p for p in permutations(range(1,k+1))]
        for g in range(len(table)):
            if table[g]>=0:continue
            orbit={induced(g,p) for p in perms}
            table[list(orbit)]=len(classes)
            classes.append((g,len(orbit)))
        orbits.append(classes)
        lookup.append(table)
    reps=[g for g,_ in orbits[5]]
    lifted=[]
    for k in range(6):
        deck=np.zeros((len(reps),len(orbits[k])),dtype=np.int64)
        for i,b in enumerate(reps):
            for subset in combinations(range(1,6),k):
                deck[i,lookup[k][induced(b,(0,)+subset)]]+=1
        assert (deck.sum(axis=1)==comb(5,k)).all()
        lifted.append(deck)
    root_edges=sum(bit(0,i) for i in range(1,6))
    erased=lookup[5][[b&~root_edges for b in reps]]
    degrees=np.array([(b&root_edges).bit_count() for b in reps])
    return orbits,lookup,lifted,erased,degrees


def polynomial(lookup):
    terms=Counter()
    for k in range(6):
        n=6-k  # vertex zero is the variable root; vertices 1,...,n-1 are in the core
        for colours in product(range(4),repeat=n-1):
            core=sum(bit(i+1,j+1) for j in range(n-1) for i in range(j)
                     if colours[i]==colours[j] or colours[i]//2!=colours[j]//2)
            prescribed=sum(bit(i,j) for i in range(1,n) for j in range(i+1,6))
            counts=tuple(colours.count(j) for j in range(4))
            for f in F:
                if (f&prescribed)!=core:continue
                ones=tuple(sum(bool(f&bit(0,i+1)) for i,c in enumerate(colours) if c==j)
                           for j in range(4))
                exterior=int(lookup[k][induced(f,(0,)+tuple(range(n,6)))])
                terms[counts+(k,),ones,exterior]+=1
                assert max(counts)<=2
    return terms


def factor(z,e,n):
    # Coefficient of q^e(1-q)^(n-e) in the cubic Bernstein basis at control z.
    if z<e or 3-z<n-e:return Q(0)
    return Q(comb(z,e)*comb(3-z,n-e),comb(3,n)*comb(n,e))


def coefficients():
    orbits,lookup,lift,erased,deg=rooted_exteriors()
    terms=polynomial(lookup)
    occ=sorted({counts for counts,_,_ in terms})
    grid=list(product(range(4),repeat=4))
    records=[]
    den=1
    for (counts,ones,h),cnt in terms.items():
        k=counts[4]
        factors=[Q(cnt,orbits[k][h][1])*prod(factor(z,e,n) for z,e,n in zip(point,ones,counts))
                 for point in grid]
        den=lcm(den,*(x.denominator for x in factors))
        records.append((occ.index(counts),k,h,factors))
    C=np.zeros((len(grid),len(deg),len(occ)),dtype='i8')
    for col,k,h,fs in records:
        nz=np.array([int(v*den) for v in fs],dtype='i8')
        C[:,:,col]+=nz[:,None]*lift[k][:,h]
    # Barycentric controls that represent deterministic root types.
    ids=[grid.index(tuple(3*int(i==j or i//2!=j//2) for j in range(4))) for i in range(4)]
    return C,den,occ,grid,ids,erased,deg,len(terms)


def interval_check(data,bounds,t_limit=10**10):
    C,den,occ,grid,ids,erased,deg,_=data
    lows=[Q(a,100000) for a,_ in bounds]
    highs=[Q(b,100000) for _,b in bounds]
    wlo=[prod(x**i for x,i in zip(lows,c)) for c in occ]
    whi=[prod(x**i for x,i in zip(highs,c)) for c in occ]
    lo=np.array([int(v*t_limit) for v in wlo],dtype='i8')
    hi=np.array([(v*t_limit).__ceil__() for v in whi],dtype='i8')
    assert int(np.max(C))*int(hi.max())*2*len(occ)<2**63
    standard=[C[0]]+[C[j,erased] for j in ids]
    deltas=[]
    crossing=[]
    for ix in range(256):
        gains=[]
        for i,A in enumerate(standard):
            diff=A-C[ix]
            val=np.maximum(diff,0)@lo+np.minimum(diff,0)@hi
            gains.append(int(min(val)))
            if i and ix==ids[i-1]:
                assert (val[deg==0]==0).all()
                crossing.extend(Q(int(v)*5,den*t_limit)/highs[4]/int(d) for v,d in zip(val,deg) if d)
        deltas.append(Q(max(gains),den*t_limit))
    other=[i for i in range(256) if i not in [0]+ids]
    marg=min(deltas[i] for i in other)
    ratio=min(deltas[i]/min(sum(highs[j]*abs(Q(grid[i][j]-grid[u][j],3)) for j in range(4))
                      for u in [0]+ids) for i in other)
    neighbors=[]
    for u in [0]+ids:
        control=grid[u]
        choices=[]
        for j in range(4):
            direction=list(control)
            direction[j]+=1 if direction[j]==0 else -1
            choices.append(3*deltas[grid.index(tuple(direction))]/highs[j])
        neighbors.append(min(choices))
    return marg,min(crossing),ratio,neighbors


def verify():
    data=coefficients()
    C,den,occ,grid,ids,erased,deg,nterms=data
    assert len(deg)==544 and len(grid)==256 and nterms==37
    # 100000ths. The largest axis is the first pair, with arbitrary interchange within pairs.
    bounds=[(32700,33000)]*2+[(8700,8900)]*2+[(16650,16900)]
    marginal,cross,ratio,near=interval_check(data,bounds)
    print('root gap',float(marginal),'cross penalty',float(cross),'slope',float(ratio),flush=True)
    assert marginal>Q(1,1000) and cross>Q(17,100)
    return dict(bounds_per_100000=bounds,exterior_types=len(deg),terms=nterms,controls=len(grid),
                occupancy_vectors=len(occ),coefficient_denominator=den,
                nonstandard_gap=str(marginal),crossing_rate=str(cross),distance_rate=str(ratio),near_corner_rates=list(map(str,near)))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--save',type=Path)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    result=verify()
    print(json.dumps(result,indent=2))
    if args.save:args.save.write_text(json.dumps(result,indent=2)+'\n')
