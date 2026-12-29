"""Integer/rational tests for F44 cuts and their stationary identities."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations
if not __debug__:raise RuntimeError("Enable assertions")
g=Q(197523360,24380792381);h=Q(720,7619)
x=Q('.844622706095829'); y=1-x
L=Q('.0408541203371268')
Lhi=L+Q('1e-16')
U=Q(4220747779222261778590902827333664874749,103301766812773489049600000000000000000000)
D=U-L
def f(a):return (a**6+(1-a)**6)*g+6*(a**5*(1-a)+a*(1-a)**5)*h
def phi(t):return t**4*((5-6*t)*h+t*g)
assert L<f(x)<Lhi
assert D/x**6<Q('.00001187')
assert D/x**6/(6*x/y-6*y/x)<Q('.000000377')
assert y**5*D/x**6<Q('1.075e-9')
assert y*D/x**6/((5-6*y)*h+y*g)<Q('4.8e-6')
assert 20*h-5*y*(6*h-g)>Q('1.45')
assert y**2*D/x**6/Q('1.45')<Q('2e-7')
assert phi(y)+y**5*D/x**6<Q('.000224781')
assert Q('.0406293404860084')<h*(x**5+y**5)<h*((x+Q('1e-16'))**5+(y-Q('1e-16'))**5)<Q('.0406293404860086')
# Two additional disjoint small components cannot occur.
assert (5*h+y*D/x**6)/16<(5-6*y)*h
# All large-side house densities lie in a narrow interval given a.
assert (D + 5*y**4*Q('.000000377'))/x**5<Q('.0000101')
# Upper bound for a rooted house on a t-neighbourhood.
H={(0,1),(0,3),(0,4),(1,2),(1,3),(2,4)}
def edge(i,j):return (min(i,j),max(i,j))in H
V=set(range(5))
for i in V:
    N={k for k in V if edge(i,k)}
    X=V-N-{i}
    if len(N)==2:
        assert sorted(sum(edge(x,z)for z in N)for x in X)==([1,1]if edge(*N)else[1,2])
        if edge(*N):assert all(sum(edge(z,x)for x in X)==1 for z in N)
    else:
        assert len(N)==3
        j,=X;k,l=[z for z in N if edge(j,z)]
        r,=N-{k,l}
        assert edge(k,r)!=edge(l,r)
for i,j in combinations(V,2):
    X=V-{i,j}
    assert any(k!=l and edge(i,k)and edge(j,l)for k in X for l in X)
def bern(P,x,y):
    n=len(P)-1
    a=[sum(P[k]*comb(k,i)*x**(k-i)*(y-x)**i for k in range(i,n+1)) for i in range(n+1)]
    return [sum(a[j]*Q(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]
# Universal cubic p t, quartic p t^2, where p=3-46/9 t+19/9 t^2.
# Work with pairs of Bernstein coefficients of P(t) and tP(t).
P=[0,3,-Q(46,9),Q(19,9)]
ctrl=[z for i in range(100) for z in zip(bern(P+[0],Q(i,100),Q(i+1,100)),bern([0]+P,Q(i,100),Q(i+1,100)))]
assert min(v for z in ctrl for v in z)>=0
# R_H(q) on the small block, via planting i.i.d. clones.
eps=Q('.00064')
assert (h-(1-eps)**5*(h-Q('.000000377')))/(5*eps*(1-eps)**4) <Q('.09475')
# Small-block degree constraints
T=6*x/y
def needed(d):return (5*T*h+6*g-6*h*(1-d)**5)/(5*T+30*(1-d))
assert needed(0)>Q('.076')
for i in range(1000):
    l=Q(i,1000);r=l+Q('.001')
    if r<=Q('.195') or l>=Q('.91'):
        assert max(bern([0]+P,l,r))<min(needed(l),h)
print('Exact component statistics and small-part root bounds passed.')
from functools import lru_cache
@lru_cache(None)
def charges(l,r):
    return max((2-l)*p-l*q for p,q in ctrl),max((5-l)*p-5*(1-r)*q for p,q in ctrl)
def verify_cut(stop,e):
    # The B-root balance rules out all a in [1/2,stop] with E<=e.
    stop,e=map(Q,(stop,e))
    best=Q(1)
    # Use separate intervals for a; a-endpoint maxima of the linear t coefficients.
    n=max(1,int((stop-Q('.5'))*1000)+1)
    for j in range(n):
        l=Q('.5')+j*Q('.001')
        r=min(stop,l+Q('.001'))
        b=1-l
        upper,lower=charges(l,r)
        gain=Q(5,2)*(r**3*upper+b**3*lower)*e+Q(15,2)*(1+2*b)*e**2
        # K(a) <= max(K(l),K(r)); K''=20ha^3+20h(1-a)^2(5a-2)+20g(1-a)^3.
        K=lambda z:h*(z**5+5*z*(1-z)**4)+g*(1-z)**5
        best=min(best,(1-r)*(L-max(K(l),K(r)))-gain)
    print('a <=',stop,'E >',e,'margin floor x1e12',best*10**12//1,flush=True)
    assert best>0
for row in [('.65','.011'),('.70','.009'),('.75','.006'),('.80','.00265'),('.825','.0011'),('.84','.000245'),('.844','.000032'),('.8446','.00000118'),('.84462','.00000014')]:
    verify_cut(*row)
# Additional lower bound on relative boundary conductance when H_W <= H_*.
assert phi(y-Q('1e-16'))>Q('.00022477985')
assert 15*Q('.00387')**2<Q('.00022477985')
for i in range(1,156):
    l=Q(i-1,1000); r=min(Q(i,1000),y)
    q=Q('.00014') if i<=100 else Q('.00003') if i<=140 else None
    if q is not None:
        assert Q('.00022477985')-phi(r) > Q('2.5')*Q('.518')*((1-l)**3+4*r**3)*q+Q('7.5')*(1+2*r)*r*q*q
print('Conductance and minimum degree bounds verified.')
