from fractions import Fraction as Q
from math import comb
from itertools import product
if not __debug__: raise RuntimeError('Requires assertions')
class P(dict):
 def __add__(s,b):
    z=P(s)
    for k,u in conv(b).items():z[k]=z.get(k,0)+u
    return z
 __radd__=__add__
 def __mul__(s,b):
    z=P()
    for k,u in conv(b).items():
     for l,v in s.items():
      i=tuple(r+t for r,t in zip(k,l))
      z[i]=z.get(i,0)+u*v
    return z
 __rmul__=__mul__
 def __neg__(s):return s*(-1)
 def __sub__(s,b):return s+-conv(b)
 def __rsub__(s,b):return -s+b
 def __pow__(s,k):
    a=conv(1)
    for _ in range(k):a=a*s
    return a
def conv(x):return x if isinstance(x,P)else P({(0,0,0):Q(x)})
m,A,B=(P({tuple(int(i==j)for i in range(3)):Q(1)})for j in range(3))
m=Q('.342')+Q('.058')*m
Y=m*A
X=Y+(m-Y)*B*Q('.5')
p=Q('.55074262')

V=Y-Q('.09261191')-Q('1.10')*(X-Q('.16815824'))
R=Q('.02')*V**2+Q('.052')*(X-Q('.16815824'))**2+360*Q('.26')**2*Q('.000325')*((m-2*X+Y)*(X-Y)-Q('.0068'))-Q('1e-8')
assert all(max(t)<=3 for t in R)
idx=list(product(range(4),repeat=3))
def term(i,t):
    a=R[t]
    for j,k in zip(i,t):a*=Q(comb(j,k),comb(3,k))
    return a
S=10**15
def check(z,n):
    if min(z.values())>0:return 1
    assert n<40
    q=n%3
    def rep(i,r):return i[:q]+(r,)+i[q+1:]
    def half(a):
       return {i:sum(comb(i[q],k)*a[rep(i,k)]for k in range(i[q]+1))//2**i[q] for i in idx}
    def rev(a):return {i:a[rep(i,3-i[q])] for i in idx}
    return check(half(z),n+1)+check(half(rev(z)),n+1)
print('PASS Bernstein',check({i:int(sum(term(i,t)for t in R)*S//1) for i in idx},0))
F=lambda s:Q(str(s))
a=F(.26)
k=1-F(.00086)/F(.0165)
r=1-2*F(.00086)/F(.153)**2
assert F(.001533)/(F(.02)*k)<F(.081)
assert F(.000174)/(F(.15)*k*(1-F(.0028)/(F(.153)*r)))<F(.00125)
assert a*F(.00125)==F(.000325)
assert 804*F(.00001915)==F(.0153966)
assert F(112.5)*F(15.69)*F(.000325)**2<F(.000188)
assert F(.006791)*(F(.55074)-F(.445))**2/a>F(.000188)
for al,t,z,b in [(.238,.363,.01143,.0648),(.26,.361,.01124,.064)]:
 al,t,z,b=map(F,[al,t,z,b])
 assert F(.37530)-(F(.0039)-21*max(0,F(.24575)-al)**2)/F(.46)-F(.46)/82>t
 h0=F(.0014)
 assert (t-h0)**3/4-F(.394)*(F(.00086)+h0*h0/2)>z
 assert (t-2*h0)**2/2>b
s=F(.0028);v=F(.081);u=F(.0026);Z=F(.000325)
G=360*(F(.01124)+F(.064)*(F(.232)-2*u-s))-F(9.522)*u-F(4.28)
M=F(82.8)*(F(.75)*v*v+(2*u+s)*v+F(.0006)+s*(3*v+3*s))
D=F(15.69)*(225*v**3+360*Z*F(5.75)*v)
assert G-M-D>1
print("PASS conversion, column charge, tiny endpoint coefficients, other constants")
