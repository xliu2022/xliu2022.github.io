"""A separate rational proof of the last exclusion, with a different partition.
Instead of computing the allowed D interval, add inequalities with nonnegative
multipliers that make its coefficient zero. This test relaxes xi to 2e-6.
"""
import math,sys
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from pathlib import Path
import numpy as np
if not __debug__:raise RuntimeError('Run with assertions')
table=Path(sys.argv[1])
sign={}
for s in (table/'grid').read_text().splitlines():
    k,*v=map(int,s.split())
    assert k not in sign and len(v)==73
    sign[k]=[F(q,10**6) for q in v]
assert sorted(sign)==[0]+list(range(24,52))
free={}
norm={}
for s in (table/'vtab').read_text().splitlines():
    k,j,*v=s.split();j=int(j)
    if k=='other':
        assert len(v)==1;free[j]=F(int(v[0]),120*1024*3**10*10**6)
    else:
        assert k=='standard' and len(v)==37
        a=list(map(int,v))
        for i in range(35,-1,-1):a[i]=max(a[i],a[i+1])
        norm[j]=a
assert sorted(norm)==sorted(free)==list(range(19))
alpha=[]
for path in (Path(__file__).resolve().parents[1]/'exact/radial').glob('*.npz'):
    a=np.load(path,allow_pickle=False)
    r,k,h=[F(str(a[t]))for t in ['r','k','c']]
    alpha.append((r,k,h+F('0.001')))
assert len(alpha)==18
K=F(2000000,33333)
b=F('0.0575');c=F('0.385');g=F('0.0306');eta=F('0.57')
tol=F(2,10**6)
hit=Counter()
def at(series,u):
    j=math.ceil(u);z=j-u
    if not z:return series[j]
    return series[j]*(1-z)+series[j-1]*z
def coeffB(wlo,whi,d,cap,s):
    # Extra rounding down included as a stress test of the argument.
    t=cap/wlo
    v=d/wlo**2
    assert 24<100*t<51
    l=math.ceil(100*t)
    g0=at(sign[0],40*s)-F(1,10**6)
    g1=((l-100*t)*at(sign[l-1],40*s)+(1+100*t-l)*at(sign[l],40*s)-F(1,10**6))
    h=min(2*t,t+F(9,5)*v/t)
    h2=1+eta*s
    cost=10*h2*h2*v+F(7,3)*h2*h2*h*t
    cost+=h2*h*(F(23,24)*t*t+F(11,2)*v)
    cost+=F(5,3)*v*v+F(8,3)*v*t*h+F(2,15)*h*t**3+v*h*h
    val=min(g0,g0+(g1-g0)*h/(2*t))-cost
    return min(wlo**4*val,whi**4*val)

@lru_cache(None)
def law(z):
    # z is the total mean (rounded down to a multiple of 1/250).
    ans=[]
    for fixed in range(int(z)+1):
        for n in range(math.ceil(z-fixed),37-fixed):
            if not n:
                ans.append((fixed,(1,),1));continue
            p=(z-fixed)/n
            a=p.numerator;d=p.denominator
            raw=tuple(math.comb(n,k)*a**k*(d-a)**(n-k)for k in range(n+1))
            assert sum(raw)==d**n
            ans.append((fixed,raw,d**n))
    return ans
@lru_cache(None)
def height(z,j):
    t=norm[j];ans=free[j]
    for i,row,total in law(z):
        cost=sum(a*b for a,b in zip(row,t[i:]))
        x=F(cost,total*120*1024*33*10**6)
        if x>ans:ans=x
    return ans
def blank(whi,d,cap,s):
    z=F(math.floor(2000*(c/whi-g*eta*s)/(1+eta*s)),250)
    h=math.ceil(40*s);l=math.floor(40*s)
    v=height(z,l)+(40*s-l)*(height(z,h)-height(z,l))
    # Slightly weaker than the primary table.
    v+=F(1,10**5)
    j=whi**3*(40+10*s+43*s*s)
    j+=min(2*cap,cap+F(9,5)*d/cap)*(F(25,2)*whi**2*(1+eta*s)**2+F(5,3)*cap)
    return v,j+5*d

def verify(zl,zh,sl,sh,deep):
    assert deep<=28
    d=b-c*zl
    lo=1-zh/10;hi=1-zl/10
    cap=c+g*eta*hi*sh
    B=coeffB(lo,hi,d,cap,sh)
    m=min(F('1.10'),sh)
    available=[(k,h)for r,k,h in alpha if r>=m]
    P=lo**6*max(k-max(0,h)for k,h in available)
    assert P>0
    # (I) P*rho^2+B*D<=s1
    s1=K*(lo**6-1+F(3,5)*zh)+tol
    r1=P*sl**2-s1
    if r1+min(0,B*d)>0:
        hit['one']+=1;return
    lam=max(0,-B)
    # Add lam times the cost constraint to (I).
    lower=max(k*lo**6*sl**2+min(0,lam*g*lo**2/2-h*lo**6)*m**2 for k,h in available)
    if lower-lam*d>s1:
        hit['price']+=1;return
    if sh<=F('0.45'):
        A,J=blank(hi,d,cap,sh)
        # Q(a)/z = 2a^2-3a^3+1.8a^4-.4a^5 increases here.
        x=zh/10
        b2=2*B-J*zh
        part=F(3,5)*K-A
        u=min(part*lo**5,part*hi**5)-K*x*x*(2-3*x+F(9,5)*x*x-F(2,5)*x**3)
        r2=2*P*sl**2+min(zl*u,zh*u)-tol
        if min(2*P,u,b2)>=F(1,4):
            hit['small']+=1;return
        if r2+min(0,b2*d)>0:
            hit['two']+=1;return
        # |b2| times I plus |B| times II cancels D.
        if B*b2<0 and abs(b2)*r1+abs(B)*r2>0:
            hit['cancel']+=1;return
    if (zh-zl)*F(5,2)>sh-sl:
        md=(zl+zh)/2
        verify(zl,md,sl,sh,deep+1);verify(md,zh,sl,sh,deep+1)
    else:
        md=(sl+sh)/2
        verify(zl,zh,sl,md,deep+1);verify(zl,zh,md,sh,deep+1)
radii=[F(j,100)for j in [0,20,25,30,35,45,60,80,100,110,120,150]]
for lo,hi in zip(radii,radii[1:]):
    for a in range(5):
        verify(b*a/(5*c),b*(a+1)/(5*c),lo,hi,0)
assert hit['small']>0 and 4*tol<F('0.00001')
v=F(1,50);d=F(1,10**5);cap=F(2,5)
C=coeffB(1-d,F(1),d,cap,v)
A,J=blank(F(1),d,cap,v)
assert C>1 and A<35 and J<60
print('PASS independent rational cover, tolerance',tol,'leaves',sum(hit.values()),dict(hit))
print('PASS independent small-region bounds',float(C),float(A),float(J))
