"""Construct and exactly check a fractional charge on forbidden graphs with two specified vertices."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parents[1]
MARKS = (3,7,8,10,12,13,14,15,16,18,21,22,23,25,26)
WEAK = {433,528,532,596,604,1536,7202,9728,9736,9800}
PAIRS = list(combinations(range(6),2))
def bit(i,j):
    return 1 << (max(i,j)*(max(i,j)-1)//2 + min(i,j))

def build(B, family):
    """Orbit ids refer to unordered distinguished pairs, invariant under label permutations."""
    masks = np.full(32768,-1,dtype=int)
    orbits = []
    for key, edges in sorted(family.items()):
        e = sum(bit(i,j) for i,j in edges)
        perms = [(tuple(p),sum(bit(p[i],p[j]) for i,j in edges)) for p in permutations(range(6))]
        aut = [p for p,g in perms if g==e]
        orb = {}
        for a,b in PAIRS:
            if (a,b) in orb: continue
            ps = {tuple(sorted((p[a],p[b]))) for p in aut}
            idx = len(orbits)
            orbits.append((key,a,b,len(ps)))
            orb.update({z:idx for z in ps})
        for p,g in perms:
            j = orb[tuple(sorted((p.index(4),p.index(5))))]
            assert masks[g] in (-1,j)
            masks[g]=j
    labels = {}
    for s in sorted(WEAK):
        def dist(i):return sum((s>>j&1)!=B[i][k] for j,k in enumerate(MARKS) if k!=i)
        # Candidate labels are needed only at the canonical and ten retained words.
        ds=list(map(dist,range(27)))
        assert ds.count(min(ds))==1 and min(ds)==1
        labels[s]=ds.index(min(ds))
    for i in range(27):
        s=sum(B[i][k]<<j for j,k in enumerate(MARKS))
        labels[s]=i
        if i in MARKS:labels[s|1<<MARKS.index(i)]=i
    labels.update({0:27,(1<<15)-1:28})
    assert len(labels)==54
    fours=list(combinations(range(15),4))
    base=np.array([sum(bit(i,j)*B[MARKS[t[i]]][MARKS[t[j]]] for i,j in combinations(range(4),2)) for t in fours])
    rows={s:np.array([sum((s>>i&1)<<j for j,i in enumerate(t)) for t in fours]) for s in labels}
    entries=[]
    for s,t in combinations(sorted(labels),2):
        i,j=labels[s],labels[t]
        if i==j or min(i,j)>=27:continue
        rule=B[i][j] if max(i,j)<27 else int(max(i,j)==28)
        v=masks[base+(rows[s]<<6)+(rows[t]<<10)+((1-rule)<<14)]
        cnt=np.bincount(v[v>=0],minlength=len(orbits))
        assert sum(cnt)>0
        kind=max(0,max(i,j)-26)
        entries.append((s,t,kind,cnt))
    return labels,orbits,entries

def check(orbits, entries, prices):
    """Prices are integers. Required floors returned separately for the three sorts of pair."""
    x=np.array(prices,dtype=np.int64)
    assert len(x)==len(orbits) and min(x)>=0 and max(x)<10**11
    costs=Counter()
    for (g,_,_,size),v in zip(orbits,prices):costs[g]+=size*v
    minima=[min(int(cnt@x) for _,_,k,cnt in entries if k==j) for j in range(3)]
    assert min(minima)>0
    return max(costs.values()),minima

def single_roles(family):
    masks=np.full(32768,-1,dtype='<i2')
    orbits=[]
    for key,edges in sorted(family.items()):
        e=sum(bit(i,j) for i,j in edges)
        perms=[(p,sum(bit(p[i],p[j]) for i,j in edges)) for p in permutations(range(6))]
        aut=[p for p,g in perms if g==e]
        orb={}
        for a in range(6):
            if a in orb:continue
            vs={p[a] for p in aut};idx=len(orbits)
            orbits.append((key,a,len(vs)))
            orb.update({v:idx for v in vs})
        for p,g in perms:
            j=orb[p.index(5)]
            assert masks[g] in (-1,j)
            masks[g]=j
    return masks,orbits
