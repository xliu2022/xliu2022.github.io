"""Independent coefficient audit: assign labelled roles directly on every six-point host."""
from math import factorial
from itertools import permutations,combinations
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
def seq(n):
    for k in range(n+1):
        for sub in combinations(range(n),k):
            for t in permutations(range(1,k+1)):
                u=[0]*n
                for i,v in zip(sub,t):u[i]=v
                yield tuple(u)
@lru_cache(None)
def flatten(p):
    s=sorted(set(p)-{0})
    return tuple(s.index(i)+1 if i else 0 for i in p)
def make():
    hosts=list(seq(6))
    # Direct injections of role labels into slots, with zero standing for a cut.
    factors=[]
    tests=[
        (4,lambda a,b,c,d: c<a<d<b and 0<P[a]<P[b]<P[c]<P[d]),
        (4,lambda a,b,c,d: c<a<d<b and 0<P[a]<P[b]<P[c] and P[d]==0),
        (3,lambda a,b,c: b<c<a and 0<P[a]<P[b] and P[c]==0),
        (3,lambda a,b,c: max(a,b)<c and P[a]*P[b]>0 and P[c]==0),
        (3,lambda a,b,c: a<max(b,c) and P[a]>0 and P[b]+P[c]==0),
        (2,lambda a,b:a<b and P[a]>0 and P[b]==0)]
    # Horizontal order a,b,c,d of a 2413 has path-height order c,a,d,b.
    for P in hosts:
        factors.append([F(2**k*factorial(6-k)*sum(fn(*ix)for ix in permutations(range(6),k)),720) for k,fn in tests])
    keys={x:i for i,x in enumerate(seq(5))}
    lin=[[(keys[flatten(P[:j]+P[j+1:])],2*int(P[j]>0)-1) for j in range(6)]for P in hosts]
    # Enumerate masks assigning each slot to a label, first flag, or second flag.
    rows=[];cnt=0
    for k in (0,2,4):
        m=3+k//2
        u={p:{} for p in seq(k)}
        for root in combinations(range(m),k):
            for f in seq(m):
                z=u[flatten(tuple(f[i]for i in root))]
                z[f,root]=len(z)
        flag={key:(cnt+i,j)for i,dct in enumerate(u.values())for key,j in dct.items()}
        cnt+=len(u)
        masks=[]
        for l in range(64):
            if l.bit_count()!=m:continue
            for r in range(64):
                if r.bit_count()!=m or (r|l)!=63:continue
                def get(x,y):
                    pos=tuple(i for i in range(6)if x>>i&1)
                    return pos,tuple(j for j,i in enumerate(pos)if y>>i&1)
                masks.append((get(l,r),get(r,l)))
        assert 360%len(masks)==0
        for h,P in enumerate(hosts):
            for ((s,x),(t,y)) in masks:
                v,i=flag[flatten(tuple(P[z]for z in s)),x]
                w,j=flag[flatten(tuple(P[z]for z in t)),y]
                assert v==w
                rows.append((v,i,j,h,360//len(masks)))
    assert cnt==71
    return factors,lin,rows
def check(row):
    a,c,t,b,w,d=row
    name='axis-%d-%d-%d-%d-%d.npz'%(a,c,t,b,w)
    f=np.load(Path('results')/name,allow_pickle=False)
    # All inner products here use Python integers, without limb splitting.
    gram=[]
    for i in range(71):
        z=f['q%d'%i].astype(object)
        gram.append((z@z.T).tolist())
    link=f['links'].tolist()
    val=[sum(link[i]*j for i,j in r)*60*2**32 for r in linear]
    for i,j,k,h,y in pairs:val[h]+=y*gram[i][j][k]
    q=F(b,1000);l=F(a,1000);r=F(c,1000);alpha=(r-l)*F(t,1000)
    def cost(v,o):
        p,e,i,x2,u,x=o
        j=x2-2*x*l-u*(r-l)+(l*l+l*r+r*r)/3
        return p-alpha*(q*i-e+q*j*F(w,2000))+F(v,360*2**64)
    ub=max(cost(v,o)for v,o in zip(val,metrics))
    assert d-1<ub*10**9<=d,(row,ub)
    return name
if __name__=='__main__':
    metrics,linear,pairs=make()
    data=[list(map(int,r.split()))for r in Path('results/axis.txt').read_text().splitlines()]
    import multiprocessing as mp
    with mp.get_context('fork').Pool(8)as pool:
        q=pool.map(check,data)
    print('Independent ordered-role and Gram checks PASS',len(q),'certificates x',len(metrics),'states')
