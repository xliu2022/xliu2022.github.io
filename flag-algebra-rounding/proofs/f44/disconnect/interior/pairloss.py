from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'global/joint'))
from pairfast import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'global/weights'))
from define import group
from fractions import Fraction as Q
from collections import Counter
def norm2(c,n):
    return 1+isqrt(sum(v*v*prod(factorial(x)for x in Counter(u).values())for u,v in c.items())//factorial(n))
def coeff(poly,n):
    m=[Counter()for k in range(n+1)]
    for key,v in poly.items():
        if v:
            for k in range(n+1):
                for u in combinations(key,k):m[k][u]+=v
    a=sum(m[0].values())
    return (a,1+isqrt(sum(v*v for v in m[1].values())-sum(m[1].values())**2//20),*[norm2(c,k) for k,c in enumerate(m) if k>1])
def cost(k,j):
    _,T=masks(k)
    val=[int(s in T)-int(s^1 in T)for s in range(1<<comb(k,2))]
    def dels(i,p):
        return (p&1 and i==0) or (p&2 and i==j)
    def near(i,p):
        return (not p&1 or adjacent(0,i)) and (not p&2 or adjacent(j,i))
    def modes(t):
        return [p for p in [1,2,3] if not dels(t,p)]
    def wt(t):
        return factorial(len(t))//prod(factorial(x)for x in Counter(t).values())
    a=[]
    for i in V:
        ds={p:{}for p in modes(i)}
        for t in combinations_with_replacement(V,k-3):
            b=list(board((0,j,i)+t))
            for p in ds:ds[p][t]=wt(t)*max(val[s]-val[s^(2*p)]for s in b)
        for p,d in ds.items():a.append((p.bit_count(),near(i,p),coeff(d,k-3)))
    def peak(rows,t):
        return tuple(max((z+t0-1)//t0 for t0,n,v in rows for z in (v[g],) if n or not t)for g in range(k-2))
    first=peak(a,0),peak(a,1)
    b=[]
    for i in V:
        for l in range(i,20):
            ds={(p,u):{}for p in modes(i)for u in modes(l)}
            for t in combinations_with_replacement(V,k-4):
                codes=list(board((0,j,i,l)+t))
                for (p,u),d in ds.items():d[t]=wt(t)*max(val[s^(2*p)]+val[s^(8*u)]-val[s]-val[s^(2*p)^(8*u)]for s in codes)
            for d in ds.values():b.append(coeff(d,k-4))
    second=tuple(max(r[g] for r in b)for g in range(k-3))
    return first,second
def calc():
    gs=group()
    assert {tuple(sorted((g[0],g[j]))) for j in [1,4,9] for g in gs}==set(combinations(V,2))
    d={}
    for j in [1,4,9]:
        for k in [5,6]:
            d[j,k]=cost(k,j)
            print(j,k,d[j,k],flush=True)
    return d
if __name__=='__main__':calc()

def ideal(k,j):
    _,T=masks(k)
    val=[int(s in T)-int(s^1 in T)for s in range(1<<comb(k,2))]
    B=[{}for _ in range(4)]
    for t in combinations_with_replacement(V,k-2):
        seq=(0,j)+t
        w=factorial(k-2)//prod(factorial(x) for x in Counter(t).values())
        codes=list(board(seq))
        for a,pol in enumerate(B):
            L=codes
            for e,i in enumerate((0,j)):
                if t.count(i)==1:
                    u=t.index(i)+2
                    L=[s for s in L if (s>>(u*(u-1)//2+e)&1)==(a>>e&1)]
            pol[t]=w*min(val[s]for s in L)
    return [coeff(pol,k-2) for pol in B]
