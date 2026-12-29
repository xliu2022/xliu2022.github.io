"""Check the F44 disconnection lemma using rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
if not __debug__: raise RuntimeError("keep assertions on")
# Relabel original 0,1,3,4,5 to 0,1,2,3,4
E={(0,1),(0,2),(0,3),(1,2),(1,4),(3,4)}
V=set(range(5))
def adj(i,j):return (min(i,j),max(i,j)) in E
for v in V:
    M={j for j in V if adj(v,j)}
    X=V-{v}-M
    connected={next(iter(M))}
    for _ in range(4): connected|={j for j in V-{v} if any(adj(i,j) for i in connected)}
    assert connected==V-{v}
    if len(M)==2:
        assert adj(*X)
        assert sorted(sum(adj(x,y) for y in M)for x in X)==([1,1]if adj(*M)else[1,2])
        assert all(any(adj(y,x)for x in X)for y in M)
        if adj(*M):assert all(sum(adj(y,x)for x in X)==1 for y in M)
    else:
        assert len(M)==3
        y,=X
        i,j=[k for k in M if adj(k,y)]
        l,=M-{i,j}
        assert adj(i,l)+adj(j,l)==1
for A in combinations(V,2):
    c=[(i,j)for i in A for j in V-set(A)if adj(i,j)]
    assert any(len({i,j,k,l})==4 for (i,j),(k,l)in combinations(c,2))
print('House roles, connectivity and all ten 2+3 cuts checked.')
# R <= .518t by elementary Bernstein bound degree three
# .518 - 3 t(1-t)^2 - (8/9)t^2(1-t)
def bernstein(P,x,y):
    n=len(P)-1
    a=[sum(P[k]*comb(k,i)*x**(k-i)*(y-x)**i for k in range(i,n+1)) for i in range(n+1)]
    return [sum(a[j]*Q(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]
assert min(min(bernstein([Q('.518'),-3,Q(46,9),-Q(19,9)],Q(i,100),Q(i+1,100)))for i in range(100))>0
H=Q('.094665')
assert Q(50068465095360201150659,528905046081400263933952)<H
a,b,m,e,p=map(Q,['.84','.16','.54','.55','.03'])
c=5*(m+b/a)
k=5*b**3*Q('.518')/a**4
# verify concave lower bounds on each interval
def check(label,E,h,z0,t0,t1):
    E,h,z0,t0,t1=map(Q,(E,h,z0,t0,t1))
    M=Q(15,2)*E/a**4
    def r(z):return (h-H*(1-z)**5-5*p**4-Q(15,2)*E/a**5)/c
    # interval split for min(3z,1) and min(2z²,1). Bound switch at .70.
    def small2(z):
        return 5*r(z)-10*t0*min(3*z,1)-c*(12*t0*(2*z*z if z<Q('.70')else 1)+Q(8,9)*t0*t0)-30*t0*p*p-k*(1-a*z)-M
    def mid(t):return h-H*(1-t)**5-5*p**4-c*(4*e*t**2+Q(8,9)*t**3)-(k+M)*t
    X=[small2(z)for z in [z0,Q(1,3),Q('.70'),1]]
    Y=[mid(t)for t in [t0,t1]]
    print(label,'small gap x 1e9 floors',[x*10**9//1 for x in X], 'mid gap x 1e9 floors',[y*10**9//1 for y in Y])
    assert min(X+Y)>0
check('broad', '.0001','.094','.1','.00175','.047')
check('refined','.0001','.0942','.046','.00125','.047')
# degree-based split and exceptional nodes
E=Q('.00002')
xi=Q('.0465')
s=E/(2*a*xi)
assert s<Q('.00026')
assert (Q('.205')-b)/Q('.851')>Q('.046')
assert xi*a/(a+s)>Q('.046') and xi+s/a<Q('.047')
assert b*E/(a*xi)<Q('.0001')
assert Q('.0944')*(a/(a+s))**5>Q('.0942')
assert Q('.549')+2*s/a<Q('.55')
assert (Q('.01')+s+Q('.0001')/(2*(Q('.40454')-Q('.46')*Q('.851'))))/a<Q('.03')
print('Degree split and exceptional-node constants verified.')
# strengthened exception version: keep the old root lower bound
a,b,E,xi,h,T=map(Q,['.844','.156','.00006','.047','.0944','.002'])
s=E/(2*a*xi);u=s/a;E1=E*b/(a*xi)
assert s<Q('.00076') and Q('.53')+2*u<Q('.534')
assert (Q('.205')-b)/Q('.85')>xi
for v in (E,E1):assert (Q('.01')+s+v/(2*(Q('.40454')-Q('.46')*Q('.851'))))/a<p
C=5*(m+b/a)
K=5*b**3*Q('.518')/a**4
M=Q(15,2)*E1/a**4
def small(z):
    r=(h-H*(1-max(xi,z-u))**5-5*p**4-Q(15,2)*E/a**5)/(C*(1+u)**4)
    return 5*r-10*T*min(1,3*z)-C*(12*T*(2*z*z if z<Q('.515')else Q('.534'))+Q(8,9)*T*T)-30*p*p*T-K*(1-a*z)-M
def mid(t):
    return h/(1+u)**5-H*(1-t)**5-5*p**4-C*(4*Q('.534')*t**2+Q(8,9)*t**3)-(K+M)*t
X=[small(z) for z in [xi/(1+u),xi+u,Q(1,3),Q('.515'),1]]
Y=[mid(t)for t in [T,xi+u]]
assert min(X)>Q('.0006') and min(Y)>Q('.00017')
print('Strengthened exception version checked.')
