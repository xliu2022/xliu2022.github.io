"""Independent rectangle proof for the root-pair lower bound, with rational endpoints."""
if not __debug__:raise RuntimeError('Enable Python assertions')
from fractions import Fraction as Q
from collections import defaultdict
from math import prod
from pathlib import Path
from functools import lru_cache
from itertools import product
import json
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def enclosure(n,k,block):
    a,b=Q(block,64),Q(block+1,64)
    f=lambda q:q**k*(1-q)**(n-k)
    y=min(b,max(a,Q(k,n))) if n else a
    return min(f(a),f(b)),f(y)
def check(case):
    rad=Q(2,1000) if case==34 else Q(35,10000)
    eps=Q(4 if case==34 else 12,10**6);delta=Q(9 if case==34 else 12,1000)
    w=[Q(1,9)+rad]*3+[Q(2,9)+rad]*3;v=[x-2*rad for x in w]
    sense=defaultdict(lambda:defaultdict(Q))
    for line in (ROOT/f'local/F{case}-sensitivity.tsv').read_text().splitlines():
        i,j,h,b,c,*tail=map(int,line.split());n,m=tail[:-1],tail[-1]
        sense[i,j][h,b,c]+=m*prod(t**s for t,s in zip(w,n))
    poly=defaultdict(list)
    for line in (ROOT/f'local/F{case}-pair.tsv').read_text().splitlines():
        row=list(map(int,line.split()));i,j=row[:2];n=row[2:8];s,k,t,l,m=row[8:];ws=v if m>0 else w
        poly[i,j].append((s,k,t,l,m*prod(a**b for a,b in zip(ws,n))))
    result={}
    for g,p in poly.items():
        # In both problems every nonzero entry depends on at most one internal root degree.
        assert not any(s and t for s,k,t,l,m in p)
        vals=[[],[]];constant=sum((m for s,k,t,l,m in p if not(s or t)),Q(0))
        for coord in range(2):
            for box in range(64):
                value=Q(0)
                for s,k,t,l,m in p:
                    n,k_=(s,k) if coord==0 else (t,l)
                    if n:value+=m*enclosure(n,k_,box)[int(m<0)]
                vals[coord].append(value)
        base=constant+min(vals[0])+min(vals[1]);chg=max(sense[g].values());net=30*(base-4*delta*chg-16*delta**2-12*eps)
        assert net>(Q(3,20) if case==34 else Q(3,10))
        result[''.join(map(str,g))]=str(net)
    return result
if __name__=='__main__':print(json.dumps({f:check(f) for f in (34,62)},indent=2))
