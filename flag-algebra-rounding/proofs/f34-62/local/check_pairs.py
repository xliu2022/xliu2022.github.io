"""Rational Bernstein and interpolation bounds for correcting erroneous pairs."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import prod,comb
from pathlib import Path
import argparse,json
ROOT=Path(__file__).resolve().parents[1]
def bern(s,k,h):
    return F(comb(4-s,h-k),comb(4,h)) if 0<=h-k<=4-s else F(0)
def split(v):
    vals=[v]
    while len(vals[-1])>1:vals.append([(a+b)/2 for a,b in zip(vals[-1],vals[-1][1:])])
    return [a[0] for a in vals],[a[-1] for a in vals[::-1]]
def bound(matrix):
    # Four dyadic splits in each of the two possible internal rooted degrees.
    boxes=[matrix]
    for _ in range(4):
        more=[]
        for mat in boxes:
            halves=list(zip(*[split(v) for v in mat]))
            for mid in halves:
                more.extend(zip(*[split(list(v)) for v in zip(*mid)]))
        boxes=more
    return min(t for B in boxes for row in B for t in row)
def check(case,rad,eps,delta):
    r=[F(1,9)]*3+[F(2,9)]*3;lo=[s-rad for s in r];hi=[s+rad for s in r]
    grid=defaultdict(lambda:[[F(0) for _ in range(5)] for _ in range(5)])
    for line in (ROOT/f'local/F{case}-pair.tsv').read_text().splitlines():
        i,j,*rest=map(int,line.split());n=rest[:6];s,k,v,l,m=rest[6:]
        w=m*prod(x**a for x,a in zip((lo if m>0 else hi),n))
        for h,g in product(range(5),repeat=2):grid[i,j][h][g]+=w*bern(s,k,h)*bern(v,l,g)
    tables=defaultdict(lambda:defaultdict(F))
    for line in (ROOT/f'local/F{case}-sensitivity.tsv').read_text().splitlines():
        i,j,h,a,b,*rest=map(int,line.split())
        tables[i,j][h,a,b]+=rest[-1]*prod(x**n for x,n in zip(hi,rest[:-1]))
    res={}
    for kind,M in grid.items():
        baseline=bound(M);change=max(tables[kind].values())
        net=baseline-4*delta*change-16*delta**2-12*eps
        res[''.join(map(str,kind))]={'baseline':str(baseline),'sensitivity':str(change),'net':str(net),'net_approx':float(net)}
    return res
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for a in ('case','error','radius','degree'):p.add_argument(a,type=int)
    a=p.parse_args();tab=check(a.case,F(a.radius,10**6),F(a.error,10**6),F(a.degree,10**6))
    print(json.dumps(tab,indent=2))
    if min(F(v['net']) for v in tab.values())<=0:raise SystemExit(2)
