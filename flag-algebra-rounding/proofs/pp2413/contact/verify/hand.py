"""Independent scalar checks for the analytic argument excluding a >= 1.12 p."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise RuntimeError("assertions required")
def fr(*args):
    return tuple(F(x) for x in args)
def Rupper(x):
    assert 0 <= x < 1
    n=10**9
    return (1-F(isqrt(int((1-x)*n*n)),n))**2
p,P,B,C,g,G=fr('.289','.305','1.673','1.731','.004363','.004365')
budget=F(5,10**8)
d,t,h=fr('.0026','.006','.009')
s,S=fr('.03468','.190625')
assert s==F('.12')*p and S==F('.625')*P
def root_ratio(r,a,b):
    return r*r/((a+r)**3*(b-r))
assert root_ratio(F('.030'),p,B)<4*g
assert root_ratio(F('.034'),P,C)>4*G
# v=.12 p-.0026. The derivative of log(v^2/((p+v)^3(C-v))) times p+v
# is .24(p+v)/v - 3.36 + .12(p+v)/(C-v).
v,V=F('.12')*p-d,F('.12')*P-d
assert F('.24')*(P+V)/v+F('.12')*(P+V)/(C-V)<F('3.36')
assert root_ratio(V,P,C)>4*G
assert budget/h**2<F('.000618')
# The high-point estimate remains valid up to t=.4 (normalized).
assert 1-p/(F('1.625')*p)<F('.4')
assert F('1.625')*P<F('.496')
assert F('.2')-F('.496')*F('.6')**2>0
assert F('1.8')*F('.496')<1
def lowgap(r,u,q):
    e=min(r,u*q)
    return e**2*(q-F(2,3)*e/u)
def L(x):return x/(C-x)
# a-H <= .006
assert F('.034')+t==F('.040')
assert (B-F('.040'))**2/B>F('1.58')
assert lowgap(d,F('1.58'),F('.00855'))>budget
assert L(s)-F('.00855')>F('.01189')
assert P+F('.034')-h==F('.330') and t+h==F('.015')
assert P+F('.040')+2*(t+h)==F('.375')
assert F('.000618')+max(F('.33')*F('.015')/F('.67'),Rupper(F('.375'))/4)+F('.54')*F('.015')**2<F('.01171')
# a-H >= .006
assert (B-S)**2/B>F('1.31')
assert lowgap(t,F('1.31'),F('.0045'))>budget
offset=F('.0045')+F('.000618')
m0=F('.030')-h
assert 1/C>F('33/67')
assert L(s)>offset+F('.54')*F('.12')**2+F('33/67')*(s-m0)
assert 2*C/(C-S)**3<1<F(9,8)
for x in (s,F('.12')+m0,S):
    assert L(x)>offset+F('.54')*min(F('.12'),x-m0)**2+Rupper(P+3*x-2*m0)/4
print('Analytic endpoint check PASS (integer square roots and exact rationals).')
