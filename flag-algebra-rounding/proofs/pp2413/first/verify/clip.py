"""Rational bounds for the long-inversion and short-component tests. No SDP input."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError('assertions required')
S=10**6
def top(x):return -(-x.numerator//x.denominator)
def sqrtup(x):return Q(isqrt(int(x*S**2))+1,S)
def cubeup(x):
    l,r=0,S
    while r>l:
        m=(r+l)//2
        if m**3*x.denominator >= x.numerator*S**3:r=m
        else:l=m+1
    return Q(r,S)
def loglo(v):
    z=v/(2+v)
    return 2*sum(z**k/k for k in range(1,12,2))
J0=Q(56,S);U=Q('2.05');e0=Q('.134');h0=Q('.16');A=U-Q('.263')
assert e0**3>24*J0*A
def cap(h):return (1-Q(isqrt(int((1-h)*S**2)),S))**2
for i in range(1600,7750):
    h=Q(i,10000)
    assert (h-e0)/(A-h+e0)>cap(h+Q(1,10000))
# A priori horizontal shortage h <= (6 J (U-p))^(1/3)
assert Q('.085')**3>6*J0*A
def test(P,Q1,end,J,scale,need=0):
    p=Q(Q1,1000);p0=Q(P,1000)
    def f(t):return max(0,t-p)/(U-t)
    Min=p0/scale
    for i in range(int(1000*Min),end):
        c=Q(i,1000)
        if need:
            h=c+Q('.001')-h0
            assert (f(c-Q('.067'))-Q('.023')-cap(h))*(1-h)>need
        else:assert f(c-e0)>cap(c+Q('.001')-h0)
    B=2*J/p0**2
    assert 2*J/(p0-h0)**2-Q('.1')*h0<=B
    assert 2*J/(p0-h0)**2<=Q('.011')
    start=int(Min*1000)
    count=0
    for i in range(start,end,10):
        lo=Q(i,1000);hi=Q(min(i+10,end),1000)
        h=Q('.085')
        for _ in range(6):
            coeff=(U-lo+h)/(1+f(lo-h))**2
            h=cubeup(6*J*coeff)
        assert Q('.9')*f(lo-h)>hi/10+Q('.011')+need
        for j in range(12):
            d=cubeup(6*J*coeff*Q(j+1,12))
            c=(lo+hi)/2
            m=f(c-d)
            v=0
            for _ in range(6):
                v=Q(int(1000*f((c+m-v)/2)),1000)
            assert 0<=v<=f(lo-d)
            cost=v*p+(U-p)*(v-loglo(v))+sqrtup(2*J*v*Q(12-j,12))+B
            for c in [lo,hi]:
                z=f(c-d)
                assert 2*(U-c+d)>=2-lo+v and z>0
                y=z-(c+z-v)**2/4-cost
                assert y>need,(P,Q1,end,i,j,c,v,float(y))
                count+=1
    return count
n=0
for upper,end,J in [(316,1020,J0),(312,1030,J0),(307,1038,Q(36,S))]:
    for a in range(263,upper,3):n+=test(a,min(a+3,upper),end,J,Q('.52'))
v=Q('.2')
assert v*(1-Q('.316'))-A*(v-loglo(v))-sqrtup(2*J0*v)-Q('.011')>Q('.038')*(1+Q('1.042'))
print('Long pairs PASS',n,'endpoint checks')
assert cap(h0)<Q('.274')*h0**2
slope=Q('.55')
assert A*slope<1 and Q('.274')*2*h0<slope*h0
k=slope*(1-h0)**3/24
assert k*Q('.163')**3>J0 and Q('.004365')*Q('.163')<Q('.053')*k
assert Q('.558')*A<=1 and Q('1.64')*Q('.316')<=Q('.52')
assert Q('.263')/Q('.52')-h0>Q('.316')
print('Short components PASS')

# Additionally retain 45 percent of K for the first .023 units on the opposite side.
U=Q('2.038')
need=Q('.45')*Q('.023')
assert Q('.067')**3>6*Q('.0000275')*Q('1.731')
assert v*(1-Q('.316'))-A*(v-loglo(v))-sqrtup(2*J0*v)-Q('.011')>Q('.038')*(1+Q('1.042'))+need
n=sum(test(a,min(a+1,307),1019,Q('.0000275'),Q('.52'),need) for a in range(285,307))
print('Retention PASS',n,'endpoint checks')
