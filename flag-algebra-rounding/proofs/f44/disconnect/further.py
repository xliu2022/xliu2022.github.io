"""Consequences of two 6-root certificates and the zero-cut equations."""
from fractions import Fraction as Q
from itertools import combinations
if not __debug__: raise RuntimeError('enable assertions')
# The absence of false twins removes diagonal corrections for step graphs.
E={(0,1),(0,3),(0,4),(1,3),(1,5),(4,5)}
assert sum(1<<(j*(j-1)//2+i)for i,j in E)==18521
adj=lambda i,j:tuple(sorted((i,j))) in E
for i,j in combinations(range(6),2):
    assert adj(i,j) or any(adj(i,k)!=adj(j,k)for k in set(range(6))-{i,j})
assert sorted(sum(adj(i,j) for j in range(6)) for i in range(6))==[0,2,2,2,3,3]
# 4 d^3 ... conservative margin for first and second root windows
deg=Q('.077')
assert 2*deg>4*Q('.0006')/Q('.039')
assert Q('.835')*Q('.093')>deg
assert 2*(deg-Q('.048'))>0
assert 2*(deg-Q('.004'))>4*Q('.00115')/Q('.044')
h=Q(720,7619);g=Q(197523360,24380792381);L0=Q('.0408541203371268')
q=Q('.853');b=1-q
def phi(t):return t**4*((5-6*t)*h+t*g)
assert phi(b)>Q('.000182')
assert Q(15)*Q('.0034')**2<Q('.000182')
assert Q('.0011')>Q('.0025')*q/2
assert 2*(deg-Q('.04'))>Q('.0025')
s=Q('.078');k=Q('.00005')
assert Q('.000182')-5*h*s**4-s**5*Q('.00001187')>Q('2.5')*Q('.518')*(1+4*s**3)*k+Q('7.5')*(1+2*s)*s*k*k
# Bound on H_X from b-root inequality. h0(a)=(L0-5a(1-a)^4 h-(1-a)^5g)/a^5.
# It is decreasing: a^6 h0' = -5L0+20 h a(1-a)^3 +5 g (1-a)^4
assert 20*h*Q('.156')**3+5*g*Q('.156')**4 <5*L0
ha=(L0-5*q*b**4*h-b**5*g)/q**5
assert ha>Q('.090049')
# Reuse the old degree gap on X, with the new lower bound for H_X.
for t in (Q('.09'),Q('.1')):
    assert ha-h*(1-t)**5-5*(Q(4,9)*(1/Q('.8446')-t)**3*t*t+Q(8,9)/Q('.8446')*t**3)>0
assert deg/q>Q('.09')
assert 6*b/q>Q('1.0339') and 6*Q('.15538')/Q('.84462')<Q('1.104')
print('PASS: target, mass, degrees, expansion, and weighted interval.')
