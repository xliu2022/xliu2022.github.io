"""Univariate polynomial checks; no floating point, no solver."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import adjacent, path
if not __debug__:raise RuntimeError("enable assertions")
h=Q(720,7619);g=Q(197523360,24380792381)
xl,xr=map(Q,['.8446227060958290','.8446227060958291'])
L0=Q('0.0408541203371268');L1=L0+Q('1e-16')
def f(x):return x**6*g+6*h*x**5*(1-x)
def F(x):return f(x)+f(1-x)
def D(q):return 6*h-6*g+(18*g-48*h)*q+(36*h-6*g)*q*q
assert D(0)>0>D(Q(1,4)) and 18*g-48*h+(72*h-12*g)/4<0
assert D(xl*(1-xl))<0<D(xr*(1-xr))
assert L0<F(xl) and F(xl)+abs(D(xl*(1-xl)))*(xr-xl)<L1
# check the two targets and all proper modules
def modules(n):
 E={(i,j)for i in range(5)for j in range(i+1,5)if j==i+1}
 if n==6:E.update((i,5)for i in range(5))
 return [s for k in range(2,n)for s in combinations(range(n),k) if all(len({tuple(sorted((u,v)))in E for u in s})==1 for v in set(range(n))-set(s))]
assert modules(5)==[] and modules(6)==[tuple(range(5))]
P=[v for v in combinations(range(20),5)if path(v)]
C=sum(all(adjacent(i,j) for j in v)for v in P for i in range(20))
assert len(P)==2520 and C==720
assert all(sum(adjacent(i,j) for j in range(20))==9 for i in range(20))
assert h*(20**5-20)==120*len(P) and g*(20**6-20)==720*C+6*180*h
print("Targets, modules and maximum enclosed",L0,L1)
def positive(fun,a,b,n=6,k=100):
 # Exact degree <= n. Form the Bernstein coefficients by rational interpolation.
 a,b=Q(a),Q(b);pts=[Q(j,n) for j in range(n+1)]
 T=[[comb(n,i)*t**i*(1-t)**(n-i)for i in range(n+1)]+[Q(i==j) for i in range(n+1)]for j,t in enumerate(pts)]
 for i in range(n+1):
    p=T[i][i];T[i]=[t/p for t in T[i]]
    for j in range(n+1):
        if i!=j:T[j]=[x-T[j][i]*y for x,y in zip(T[j],T[i])]
 for j in range(k):
    U=[fun(a+(b-a)*(j+t)/k) for t in pts]
    assert all(sum(y*t for y,t in zip(U,r[n+1:]))>0 for r in T)
P0=Q('.039');U=Q('.040855');l=Q('.7')
assert L1<U and 6*(1-xr)>Q('1.1')*xr
positive(lambda w:L0-Q('.0001')-f(1-w)-P0*w**6-6*(1-w)*w**5*((g-P0)/l+h),Q(60,67),1)
def role(t):return Q(20,9)*t**3*(1-t)**2+5*t*t*(1-t)**3
positive(lambda t:Q('.23')-role(t),0,1,5)
positive(lambda t:Q('.5')-Q(20,9)*t**3*(1-t)-5*t*t*(1-t)**2,0,1,4)
positive(lambda a:L0-Q('.001')-F(a)-6*a*(1-a)**5*Q('.23'),'.5','.8')
# a>=.8, H_A<.01. Each difference below has a factor (1-a).
positive(lambda a:L0*sum(a**j for j in range(6))-6*a**5*Q('.01')-g*(1-a)**5-6*h*a*(1-a)**4-6*a*(1-a)**4*Q('.23')-Q('.05'),'.8',1,5)
assert 6*Q('.8')**5*(Q('.01')-Q('.5')/256)>Q('.015')
print("Interpolation, role counts, split and descent PASS")
# Independent necessary condition on large modules in a general maximizer
eh=Q('.094664375')-h
def cost(a):
 b=1-a
 return F(a)+6*eh*(a**5*(b-a*(1-xr)/xr)+b**5*(a-b*(1-xr)/xr))
positive(lambda a:L0-Q('.001')-cost(a)-6*a*(1-a)**5*Q('.23'),'.5','.8')
positive(lambda a:L0-Q('.00001')-cost(a),'.8','.84')
assert Q('.84')**6+Q('.16')**6 < xl**6
# If BOTH first layers can be repaired
p=Q('.051')
assert 6*(1-Q('.844625'))/Q('.844625')>Q('1.1')
assert Q('.84462') < xl-Q('.00000125') < xr+Q('.00000125') < Q('.844625')
assert Q('1.1')/p>6*(1-xl)/xl
c=p**5/xl**6
assert c<Q('.000001')
X=Q('.844625');Y=Q('.15538')
inc=eh*p**4*((X**6+Y**6)*6*9*p+6*(X**5*Y+Y**5*X))/(1-c)
assert inc<Q('1.6e-9')
print("General module exclusion and conditional increments PASS, excess < 1.6e-9")
# The low path density case when A is an arbitrary module.
positive(lambda a:L0*sum(a**j for j in range(6))-6*a**5*Q('.01')-(1-a)**5-6*a*(1-a)**4-6*a*(1-a)**4*Q('.23')-Q('.04'),'.8',1,5)
print("Low P5 case, general graphs PASS")
seen={0}
for _ in range(20):
    seen.update({i for i in range(20) if any(i!=j and not adjacent(i,j) for j in seen)})
assert len(seen)==20
print("Complement connectivity PASS")
# Vary the mass of the smaller block in a genuine extremizer
positive(lambda a:L0-(h+eh)*(a**5+5*a*(1-a)**4)-g*(1-a)**5,'.8','.84432',5)
assert xl>Q('.84432') and 5*Q('.8')>6*(1-xl)/xl*Q('.2')
print('Large module mass > 0.84432 PASS')
