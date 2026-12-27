"""Projection of the bad-profile kernel onto the scalar spectral bound.

Run after trans_check.py on the same trans_top.json.  This script uses the
standard library only.  All inequalities are verified by integers or Fractions.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from math import isqrt
from pathlib import Path
import sys,json

V=tuple(range(1,8))
PAIRS=tuple(combinations(V,2))
GL=[(0,)+p for p in permutations(V)
    if all(p[i-1]^p[j-1]==p[(i^j)-1] for i,j in PAIRS)]
S=10**8
b=F(147,500)
k=40
q=1-k*F(3,175)

def check(x):
    if not x:raise ArithmeticError('verification failed')

def sqrt_floor(x,den):
    return F(isqrt(x.numerator*den**2//x.denominator),den)

def data(row):
    check(len(row)==16 and all(type(n)==int and n>=0 for n in row))
    x,h,*c=row
    h=F(h,S)
    adj=[0]+[(x>>(7*i))&254 for i in V]
    raw=[2*S*adj[i].bit_count()+c[i-1] for i in V]
    C=[7*v-sum(raw) for v in raw]
    L=49-F(sum(raw),S)
    # z^2 is a lower bound for the scalar majorant B_X.
    a=sqrt_floor(k*b*L/7,10**8)
    B=7/b*(h*h-max(0,h-a)**2/q)
    check(B>0)
    z=sqrt_floor(B,1000)
    return z,C,adj

def dot(x,y):
    return F(sum(a*b for a,b in zip(x,y)),2*(7*S)**2)

def triangles(adj):
    return [sum(1<<i for i in t) for t in combinations(V,3)
            if all(adj[i]>>j&1 for i,j in combinations(t,2))]

def pair_count(a,b,tri):
    # At an active root i, common neighbours must be independent in P_i.
    support=[]
    for i in V:
        w=a[i]&b[i]
        if all((j^l)==i for j,l in combinations([j for j in V if w>>j&1],2)):
            support.append(i)
    # The active roots span no triangle in either profile.
    for d in range(len(support),-1,-1):
        for subset in combinations(support,d):
            m=sum(1<<i for i in subset)
            if not any(t&m==t for t in tri):return d
    raise ArithmeticError

def verify(path):
    table=json.loads(Path(path).read_text('utf8'))
    check(len(table)==744 and len(GL)==168)
    light={};heavy=[]
    for r in table:
        z,c,a=data(r)
        if r[0].bit_count()==22:
            for p in GL:
                u=[0]+[sum(1<<j for j in V if a[p[i]]>>p[j]&1) for i in V]
                v=[c[p[i]-1] for i in V]
                key=tuple(u)
                check(light.setdefault(key,(z,v))==(z,v))
        else:
            check(r[0].bit_count()<22)
            heavy.append((z,c,a))
    check(len(light)==252 and len(heavy)==741)
    T={a:triangles(a) for a in light}
    gaps=[F(100)]*3
    n=[0]*3
    def record(i,v):
        check(v>=0)
        gaps[i]=min(gaps[i],v)
        n[i]+=1
    for row in table:
        z,c,a=data(row)
        t=triangles(a)
        if row[0].bit_count()<22:
            # The large-large block uses the K4-free bound and Cauchy.
            record(2,z*z-F(49,6)-dot(c,c))
            # For some orbits the rearrangement inequality suffices
            # even if all seven roots are active.
            upper=max(F(49,2)+dot(sorted(c),sorted(c1))-z*z1
                      for r in table if r[0].bit_count()==22
                      for z1,c1,_ in (data(r),))
            if upper<=0:
                record(1,-upper)
                continue
        for d,(z1,c1) in light.items():
            r=pair_count(a,d,t+T[d])
            record(int(row[0].bit_count()<22),z*z1-7*r+F(49,2)-dot(c,c1))
    print('Light-light, mixed, heavy:',n)
    print('Minimum rational slack for each test:',*[str(t) for t in gaps])
    print('PASS for k =',k,'b =',b,'q =',q)

if __name__=='__main__':
    source=Path(__file__).resolve().parent/'trans_top.json'
    if not source.exists():source=source.parent.parent/'trans_top.json'
    verify(sys.argv[1] if len(sys.argv)>1 else source)
