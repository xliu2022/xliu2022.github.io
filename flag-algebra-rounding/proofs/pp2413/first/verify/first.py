"""First component, derivative, and exclusion of early contact. Exact rational checks."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
if not __debug__:raise RuntimeError
def a(*s):return tuple(map(Q,s))
W=10**9
T={tuple(map(int,r.split()[:-1])):Q(int(r.split()[-1]),W) for r in Path('results/axis.txt').read_text().splitlines()}
q,t,g,G=a('.52','.45','.004363','.004365')
assert Q('.104739955')/24>g and Q('.104746875')/24<G
assert T[520,1000,558,1640,1880]/q**4<Q('.006139')
assert T[520,1000,558,1640,1340]/q**4<Q('.006470')
u,v,A,B=a('.285','.307','1.673','1.731')
M=T[520,1000,577,1690,1930]/q**4
L=T[520,1000,310,1690,1800]/q**4
Z=T[450,1000,577,1690,1910]
assert Q('.577')*B<1 and v*Q('1.69')<q
def sqrtlo(x):return Q(isqrt(int(x*W**2)),W)
def cap(h):return (1-sqrtlo(1-h))**2
j=Q('.0000265')/Q('.991')**4
assert Q('.105')**3>24*j*B
assert Q('1.009')/Q('.991')<Q('1.019')
for i in range(1200,7340):
    h=Q(i,10000)
    assert (h-Q('.105'))/(B-h+Q('.105'))>cap(h+Q('.0001'))
d=Q('.12')
assert cap(d)<Q('.27')*d*d
slope=Q('.577')
k=slope*(1-2*Q('.27')*d/slope)**3/24
assert k*d**3>j and G*d<Q('.032')*k
# geometry, including the support of the derivative charges
assert Q('.308')/q+Q('1.009')*d<Q('.715')
assert Q('.991')-Q('.1')>Q('.715')
assert Q('1.009')*v*(1/q-1)/(A-v*(1/q-1))<Q('.21')
assert Q('.21')+Q('.308')/q<Q('.991')
assert (Q('.1')/Q('1.009'))**3*A/6>j and Q('.1')*Q('.991')>Q('.023')*Q('1.009')
# F(p) >= .1 implies a horizontal shortage for the R samples below .1, integrated in y
assert Q('.03')<=Q('1.979')-Q('.325')-Q('1.624')
assert Q('1.02')**2<Q('1.041') and Q('1.624')*3>Q('4.8')
assert Q('.125')**3>6*Q('1.732')*Q('.00015')
assert Q('1.55')>Q('1.47')*Q('1.020')
# Compare with standard path extended by .107p
r=Q('.107')
base=g*(1+r)**4-r**3/(3*u*(A-r*v))
other=(Q('.308')/Q('.286'))**4
floor=base-(M-base)*other
assert floor>Q('.00514')
lam=Q('.31')
assert (1-lam)*Q('.31')*B<1-2*lam
assert (1-lam)*Q('.31')*B*Q('1.8')+Q('.064')<2-4*lam
sm=Q('.28')
assert (1-lam)*L+lam*G*sm**3*(4-3*sm)<floor
assert Q('1.93')+Q('.064')<2
assert t*(1/q-sm)>1-sm
for x in (sm,Q('1.025')):
    assert G*x**4+Z*(1/q-x)**4<floor
print('Branch bounds PASS, lower score / p^4 >',float(floor-Q(1,W)))
e=Q('.023');r=Q('.055');rho=Q('.45')
assert Q('.31')*B+rho<1 and Q('.31')*B*Q('1.8')+Q('.064')+2*rho<2
assert rho*e*(r*r-r*B*e+(B*e)**2/3)>(L-base)*v**4+(M-base)*(Q('.308')/Q('.991'))**4
assert r>B*e
print('Contact budget PASS')
# additional test which allows an impure prefix ending at an inversion-free rank
z=Q(11,111)
w=Q('.012')
# For h <= 1.11 p the integral weight is bounded using h = 1.11 p,
# then the upper estimate decreases with p.
h=Q('1.11')*u
assert 1>6*z and Q('1.63')<A-Q('.11')*v
assert 2*z*h>2*Q('1.63')*w and 4*z*h>3*Q('1.63')*w
assert w*(2*z*h-Q('1.63')*w)<4*g*h**3
for i in range(2000):
    s=Q(i,10000);r=s+Q('.0001')
    D=4-6*r+4*r*r-2*r**3
    H=Q('1.11')*v
    assert H*(1+3*r)<1
    assert max(0,2*z-s)*(1+3*r)**2<4*g*D*(1+sqrtlo(1-H*(1+3*r)))**2
print('Flexible endpoint PASS')
# The first isolated prefix cannot end before 1.099p.
stop=Q('.099')
assert Q('.104')**2 < 4*g*Q('1.63')*u*Q('1.104')**3
Mcap=Q('.005786')
for i in range(25000,99000,10):
    lo=Q(i,10**6);hi=lo+Q('.00001')
    assert G*(1+hi)**4-Q('1.936')*lo**3/(6*v*B)<Mcap
assert Q('1.936')*k*Q('.183')**3>(Mcap-Q('.00514'))*v
assert Q('1.105')*v+Q('.12')<Q('.46')
assert Q('1.009')*Q('.46')+Q('.21')<Q('.991')
ext=Q('.105')
for i in range(25000,99000,10):
    lo=Q(i,10**6);hi=lo+Q('.00001')
    profit=g*((1+ext)**4-(1+hi)**4)-G*((ext-lo)**4+Q('.183')**4)
    assert profit>(ext**3-lo**3)/(3*u*(A-ext*v))
print('First component beyond 1.099p PASS')
# Right endpoint of the first component. All variables in units b=1.
assert j<Q('.0000275')
assert A**2*Q('.04')**3/(6*Q('1.04'))>j
B0=Q('.00068')
assert 2*j/u**2<B0 and 2*j/(u-Q('.16'))**2-Q('.016')<B0 and 2*j/(u-Q('.16'))**2<Q('.0036')
def capall(z):
    return max(cap(z+B0)+B0, Q('.04')+cap(z-Q('.16')), (z/10+Q('.0036'))/Q('.9'))
def enclose(loss,factor,s0,t1):
    one=Q(1)
    assert (one/rootgap(v/factor+B0))-one<Q('.57')
    assert (one/rootgap(v/factor-Q('.16')))-one<Q('.57')
    lam=next(Q(i,10**6) for i in range(50001) if i**3*B**2>=6*loss*10**18)
    for i in range(2850,3070):
        l=Q(i,10000);r=Q(i+1,10000)
        def lower(k):return (1-lam)*B/(B-(k-1)*l)-1
        R0=capall(s0*r)
        assert lower(s0)>R0 and (lower(s0)+1)/(B-(s0-1)*l)>Q('.57')
        assert lower(t1)>R0+2*Q('.27')*Q('.12')**2
    print('Endpoint factor',float(t1),'PASS')
def rootgap(z):return sqrtlo(1-z)
enclose(Q('.0000275'),q,Q('1.682'),1/Q('.58'))
assert Q('1.889')*v<Q('.58') and Q('1.985')*v<Q('.61')
X=T[580,1000,577,1889,950]/Q('.58')**4
Y=T[580,1000,577,1889,1930]/Q('.58')**4
assert ((X-base)*v**4+(Y-base)*(Q('.308')/Q('.991'))**4)/Q('.986')<Q('.0000134')
enclose(Q('.0000134'),Q('.58'),Q('1.588'),Q('1.625'))
assert Q('1.625')<1/Q('.61')
assert T[610,1000,577,1985,1930]/Q('.61')**4<Q('.005964')
assert 2*j/(u-Q('.16'))**2<Q('.0036')
assert Q('1.02')/Q('.98')<Q('1.042')
assert Q('.325')*(1/q-1)*Q('1.02')/(Q('1.654')-Q('.325')*(1/q-1))<Q('.24')
assert Q('.98')-Q('.325')/q>=Q('.355')
assert Q('.269')/Q('1.020')>Q('.263')
assert Q('.104739955')*32/3>Q('1.117226')
assert Q('.285')*Q('.588')>Q('.16')
assert Q('.04')**3*A*A>6*Q('.0000275')
assert Q('.04')*(2*B+1)/3<Q('.16')
assert Q('.289')-Q('.055')*Q('1.006')==Q('.23367')
