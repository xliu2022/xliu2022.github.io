"""Seed objective via the remaining five points of each rooted P3."""
from fractions import Fraction as Q
from math import comb,lcm
from itertools import combinations
from pathlib import Path
import numpy as np
def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out
def coeff(poly,n):
    return [sum((v*Q(comb(i,k),comb(n,k)) for k,v in enumerate(poly)),Q(0)) for i in range(n+1)]
def objective(hs):
    w=mul([Q('.832'),-1],[Q('.832'),-1])
    u=[Q('.35')*x for x in mul([Q('.168'),-1],[Q('.168'),-1])]
    u[0]-=Q('.00024')
    v=mul([0,0,Q('.12')],mul([Q('.16'),-1],[Q('.16'),-1]))
    K=coeff(mul(w,u),5)
    E=[x/20 for x in coeff(w,3)]
    V=[x/5 for x in coeff(v,4)]
    base=lcm(*(v.denominator for v in K+E+V))
    K,E,V=[[int(t*base) for t in vec] for vec in (K,E,V)]
    values=[]
    masks=[(1<<i)|(1<<j)|(1<<k) for i,j,k in combinations(range(8),3)]
    for m in hs.tolist():
        A=[0]*8
        for j in range(1,8):
            for i in range(j):
                if m>>(j*(j-1)//2+i)&1:
                    A[i]|=1<<j; A[j]|=1<<i
        ans=0
        for mark in masks:
            if sum((A[i]&mark).bit_count() for i in range(8) if mark>>i&1)!=4:continue
            tail=255^mark
            outside=sum(1<<i for i in range(8) if tail>>i&1 and not A[i]&mark)
            inside=tail^outside
            d=outside.bit_count()
            ans+=K[d]
            for i in range(8):
                if inside>>i&1:
                    ans+=V[inside.bit_count()-1-(A[i]&inside).bit_count()]
                    if d:ans+=E[d-1]*(A[i]&outside).bit_count()
        values.append(ans)
    return np.array(values,dtype=object),56*base
def certify(hs,terms,hits,squares):
    z=np.load(Path(__file__).with_name('seed.npz'),allow_pickle=False)
    cnt,gram=squares(z,terms)
    m=int(z['m']);assert m>0 and z['m'].dtype.kind=='i' and np.array_equal(cnt,hits)
    y,d=objective(hs)
    lower=Q('.1120645562')
    assert (9*lower/Q(174,625)+28)**2<1000
    den=lcm(d,40320<<80,28*lower.denominator<<40)
    val=y*(den//d)+gram*(den//(40320<<80))+(cnt.astype(object)*lower.denominator-28*lower.numerator)*m*(den//(28*lower.denominator<<40))
    print('seed',m,'/ 2^40','largest',str(Q(max(val),den)),'strict margin > 0.000002',max(val)*500000<-den,flush=True)
    assert max(val)*500000<-den
    assert Q(max(val),den)==-Q(32587542449982632939093558171,15495265021916023357440000000000000)
