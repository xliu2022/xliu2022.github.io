"""Canonical colors R0,R1,R2,T0,T1,T2. Terminal diagonal differs by case."""
from itertools import combinations,product,permutations
from functools import lru_cache
from collections import Counter
from math import factorial,prod
from fractions import Fraction as Q
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
EDGES={34:('01','02','03','04','12','15'),62:('01','03','04','05','12','13','45')}
PAIRS=list(combinations(range(6),2))
def template(case,i,j):
    if i==j:return -1 if i<3 else int(case==62)
    if i<3 and j<3:return 1
    if i>=3 and j>=3:return 0
    return int(i%3!=j%3)
def edges(case):return {tuple(map(int,s)) for s in EDGES[case]}
@lru_cache(None)
def catalog(case):
    F=edges(case);aut=sum({tuple(sorted((p[i],p[j]))) for i,j in F}==F for p in permutations(range(6)))
    mult=720//aut;rows=[];zero=Counter();singles=Counter();hist=Counter()
    bads=[{(a,b) for a,b in product(range(6),repeat=2) if template(case,a,b) not in (-1,int((i,j) in F))} for i,j in PAIRS]
    for c in product(range(6),repeat=6):
        bad=tuple(h for h,(u,v) in enumerate(PAIRS) if (c[u],c[v]) in bads[h])
        hist[len(bad)]+=1;rows.append((c,bad))
        if not bad:zero[tuple(c.count(i) for i in range(6))]+=1
        elif len(bad)==1:
            u,v=PAIRS[bad[0]];i,j=sorted((c[u],c[v]))
            n=tuple(c.count(k)-(k==i)-(k==j) for k in range(6))
            singles[(i,j,n)]+=1
    return rows,zero,singles,mult,hist
def margins(case,lo,hi):
    rows,zero,singles,mult,hist=catalog(case)
    losses=Counter();gains=Counter()
    for n,count in zero.items():
        if max(n)==6:continue
        for i,j in ((i,j) for i in range(6) for j in range(i,6)):
            coef=n[i]*(n[j]-(i==j))
            if not coef:continue
            losses[i,j]+=mult*count*coef*prod(lo[k]**(n[k]-(k==i)-(k==j)) for k in range(6))
    for (i,j,n),count in singles.items():gains[i,j]+=mult*count*(1+(i==j))*prod(hi[k]**n[k] for k in range(6))
    return losses,gains
def symmetric_classes(i,j):
    if i==j:return 'TT'
    if j<3:return 'RR'
    if i>=3:return 'TT-distinct'
    return 'RT-matched' if i%3==j%3 else 'RT-other'
if __name__=='__main__':
    for c in EDGES:
        rows,zero,sing,aut,hist=catalog(c)
        r=[Q(1,9)]*3+[Q(2,9)]*3;l,g=margins(c,r,r)
        print(c,'labellings',aut,'histogram',sorted(hist.items()),'mixed occupations',[(z,n) for z,n in zero.items() if max(z)<6])
        print({symmetric_classes(*ij):(float(v),float(g[ij]),float(v-g[ij])) for ij,v in l.items()})
