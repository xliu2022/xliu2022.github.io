"""Projection of the whole first component. All checks rational."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_left
if not __debug__:raise RuntimeError
N=2000
H=10**9
pmin,pmax,g,B,z=map(F,('.285','.307','.004363','1.63','3/28'))
amax=F('1.12')*pmax
def keep(s):
    x=amax*(1+2*s)
    assert x<1
    rt=F(isqrt(int((1-x)*H**2)),H)
    return max(s*(1-s)/(1-amax*(1-s)), (1+2*s)**2/(4*(1+rt)**2))
def q(s):return 4-6*s+4*s*s-2*s**3
def ceil(v):return -(-v.numerator//v.denominator)
assert 6*z<1 and F('1.673')-F('.12')*pmax>B
assert 2*z< F('.215') and F('.215')*amax<F('.12')
assert 1-2*F('.215')>amax
assert z/(B*F('1.025')*pmin)<F('.24')
assert 1/F('1.12')**2>B*pmax*F('.24')
assert F('.12')*pmax<F('.055')
S=[F(i,N)for i in range(431)]
top=[keep(s)+F('.54')*s*s for s in S]
assert top==sorted(top) and top[-1]<F('.35')
fine=[F(i,20000) for i in range(4301)]
ratio=max((2*z-u)*keep(v)/(g*q(v)) for u,v in zip(fine,fine[1:]))
assert ratio<1
print('Cut coefficient ratio <',ceil(H*ratio),'/',H)
# The y and T coordinates both use a^2 as unit. T=F(a)/a^2.
# On bins j,k for T,y, lower-bound s by the inverse of the suffix mass upper bound.
def slope(d):
    i=bisect_left(top,F(max(0,d),N))
    s=S[min(len(S)-1,max(i-1,0))]
    return (2*z-s)/(g*q(s)), 2*B*F('1.12')*pmin/(N*g*q(s))
lines=[slope(d)for d in range(-1,1201)]
assert F('0.60')>F('.35')+F('.24')
def bound(j):
    v=0
    for k in range(min(480,j+1)):
        i,b=lines[j-k] # d=j-k-1
        v+=max(0,ceil(H*(i-b*k)))
    return v
ans=max(bound(j)for j in range(1200))
assert ans<N*H
print('Integrated weight at most',ans,'/',N*H)
