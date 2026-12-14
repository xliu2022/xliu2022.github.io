"""Independent positive-minor and matching-polynomial verification; no numerical solver."""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import defaultdict
from math import comb,factorial,isqrt,lcm
from pathlib import Path
from functools import lru_cache
import hashlib,json
import numpy as np
R=Path(__file__).resolve().parents[1];C=R/'certificates'
def ceilroot(x):
    den=10**12;t=isqrt(x.numerator*den**2//x.denominator)
    return Q(t+(t*t*x.denominator<x.numerator*den**2),den)
@lru_cache(None)
def blossom(m,h,b,j):
    # Average over all positions of the j right interval endpoints.
    lo=Q(b,4);hi=lo+Q(1,4);v=0
    for choose in combinations(range(4),j):
        prod=1
        for k in range(m):
            q=hi if k in choose else lo;prod*=q if k<h else 1-q
        v+=prod
    return v/comb(4,j)
def points(raw):
    ns=list(dict.fromkeys(n for n,*_ in raw));q=defaultdict(lambda:np.zeros(len(ns),dtype=object));ids={n:i for i,n in enumerate(ns)}
    for n,m,h,u,l,w in raw:
        for bx,by,i,j in product(range(4),range(4),range(5),range(5)):
            q[bx,by,i,j][ids[n]]+=w*blossom(m,h,bx,i)*blossom(u,l,by,j)
    return ns,set(tuple(Q(v) for v in a) for a in q.values())
@lru_cache(None)
def match(a,b):
    d=len(a);dp=[0]*(1<<d);dp[0]=1
    for left in a:
        nxt=dp.copy()
        for mask,w in enumerate(dp):
            if w:
                for i,right in enumerate(b):
                    if not(mask>>i&1):nxt[mask|(1<<i)]+=w*(9 if left==right else -1)
        dp=nxt
    return tuple(factorial(j)*sum(v for i,v in enumerate(dp) if i.bit_count()==j) for j in range(d+1))
def slots(n):return tuple(k for k,t in enumerate(n) for _ in range(t))
def det_ratio(H,b):
    # For a positive-definite H, -det([H,b;b',0])/det(H)=b' H^{-1} b.
    n=len(b);M=[row+[v] for row,v in zip(H,b)]+[b+[0]];last=1
    for k in range(n):
        pivot=M[k][k];assert pivot>0
        for i in range(k+1,n+1):
            for j in range(k+1,n+1):M[i][j]=(pivot*M[i][j]-M[i][k]*M[k][j])//last
        last=pivot
    return Q(-M[-1][-1],last)
def verify():
    info=json.loads((C/'multipliers.json').read_text());cert=json.loads((C/'single-pair.json').read_text());raw=defaultdict(list)
    for row in (R/'local/F26-pair.tsv').read_text().splitlines():
        f=list(map(int,row.split()));raw[f[1]].append((tuple(f[2:12]),*f[12:]))
    for typ,t in raw.items():
        ns,vs=points(t);words=list(map(slots,ns));d=4;name='missing' if typ==7 else 'extra'
        mats=[np.array([[match(a,b)[j] for b in words] for a in words],dtype=object) for j in range(3,5)]
        t1=np.array([[10*n[i]-4 for i in range(10)] for n in ns],dtype=object)
        t2=np.array([[[int(t1[z,i]*t1[z,j])-sum((10*(i==k)-1)*(10*(j==k)-1) for k in a) for j in range(10)] for i in range(10)] for z,a in enumerate(words)],dtype=object)
        for v in vs:
            key=hashlib.sha256('|'.join(map(str,v)).encode()).hexdigest()
            den=lcm(*(z.denominator for z in v));w=np.array([int(z*den) for z in v],dtype=object);scale=10**4*den
            base=Q(sum(w),scale);lin=list(w@t1);H=np.tensordot(w,t2,axes=1).tolist()
            sq=[Q(int(w@g@w),den**2*(factorial(j)**2)*10**(8-j)) for j,g in enumerate(mats,3)]
            for ep,record in cert.items():
                eta=Q(int(ep),10**6);value=base
                if eta:
                    mu=Q(info[str(eta)][str(len(ns))][key]);denH=2*scale*mu.denominator
                    M=[[int(c)*mu.denominator+(2*scale*mu.numerator if i==j else 0) for j,c in enumerate(row)] for i,row in enumerate(H)]
                    loss=det_ratio(M,lin)*denH/(4*scale**2)+eta*mu
                    value-=loss+sum(ceilroot(q*eta**j) for j,q in enumerate(sq,3))
                assert 30*value>=Q(record[name]),(typ,ep)
        assert len(vs)==len(next(iter(info.values()))[str(len(ns))]);print('PASS',name,len(vs),'independent Bernstein controls',flush=True)
    B=[tuple(map(int,l.split())) for l in (R/'local/F26-sets.txt').read_text().splitlines()]+[(i,)*6 for i in range(10)]
    w=[-720*11111]*60+[-480]*10
    out=json.loads((C/'deficit.json').read_text())
    actual=[Q(sum(a*b*match(x,y)[j] for x,a in zip(B,w) for y,b in zip(B,w)),11111**2*factorial(j)**2*10**(12-j)) for j in range(3,7)]
    assert actual==list(map(Q,out['squared_norms']))
    print('PASS independent tangent tensors for the template density',flush=True)
if __name__=='__main__':verify()
