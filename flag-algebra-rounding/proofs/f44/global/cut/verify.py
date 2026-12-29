"""F44 cutting lemmas. All decisions use integers or fractions."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations
if not __debug__: raise RuntimeError('enable Python assertions')
h=Q(720,7619)
g=Q(197523360,24380792381)
L=Q('.0408541203371268')
x=Q('.844622706095829')
assert g*(x**6+(1-x)**6)+6*h*(x**5*(1-x)+x*(1-x)**5)>L
def bern(P,x,y):
    n=len(P)-1
    a=[sum(P[k]*comb(k,i)*x**(k-i)*(y-x)**i for k in range(i,n+1)) for i in range(n+1)]
    return [sum(a[j]*Q(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]
def pos(P):
    assert min(min(bern(P,Q(i,100),Q(i+1,100)))for i in range(100))>0
pos([Q('.518'),-3,Q(46,9),-Q(19,9)])
pos([Q('.252'),0,-3,Q(46,9),-Q(19,9)])
E={(0,1),(0,2),(0,3),(1,2),(1,4),(3,4)}
def edge(i,j):return (min(i,j),max(i,j)) in E
for i,j in combinations(range(5),2):
    rows={}
    for k in set(range(5))-{i,j}:rows.setdefault(2*int(edge(i,k))+int(edge(j,k)),[]).append(k)
    key=tuple(sorted(2*int(edge(i,k))+int(edge(j,k)) for k in set(range(5))-{i,j}))
    assert key in ([(1,2,3),(0,2,3),(0,1,3),(0,1,2),(1,2,2),(1,1,2)] if edge(i,j) else [(1,3,3),(2,3,3),(1,2,3)])
    if len(rows)==2:
        (k,), (r,s)=sorted(rows.values(),key=len)
        assert edge(k,r)!=edge(k,s)
def moment(D,X,e0=None):
    D,X=map(Q,(D,X))
    C=3 if e0 is None else Q(7,3)
    m=1-D;E=Q('.0001')
    for j in range(810,900):
        a=Q(j+1,1000);b=1-Q(j,1000)
        net=(L-h*m**5-Q('7.5')*E)/m-5*b**4*Q('.252')-5*b**3*Q('.518')*m-Q('7.5')*E-X*(Q(40,9)*a**3+5*C*a*a*m)
        assert net>0,(D,X,j,net)
    print('moment',D,X,C,'verified')
for D,X,Y in [('.30','.002','.0025'),('.35','.0034','.0041'),('.40','.0048','.0057')]:
    moment(D,X);moment(D,Y,True)

def cut(E0,A,xi,T,ed,fixed=False):
    E0,A,xi,T=map(Q,(E0,A,xi,T))
    low=Q('.843');b=1-low
    def mixed(aa,bb):
        return (10*aa**3*(3*xi if fixed else Q('.518'))+25*bb**3*Q('.518'))*Q('.795')*E0/2+15*E0**2
    # If a lies in [l,r], relation (7) and the B-root identity imply h_A>=lower(l,r).
    def lower(l,r):
        return (L-5*r*(1-l)**4*h-(1-l)**5*g-mixed(r,1-l)/(1-r))/r**5
    for j in range(810,843):
        assert lower(Q(j,1000),Q(j+1,1000))>h
    h0=lower(low,A)
    s=0 if fixed else E0/(2*low*xi);u=s/low
    assert s<Q('.00036') and (Q('.205')-b)/A>xi
    p=Q('.03')
    assert (Q('.024')+s)/low <p
    C=3/low
    K=5*b**3*Q('.518')/low**4
    M=Q('7.5')*E0*(1 if fixed else b/(low*xi))/low**4
    if ed:assert Q('.549')+2*u<Q('.55')
    def small(z):
        r=(h0-h*(1-max(xi,z-u))**5-5*p**4-Q('7.5')*E0/low**5)/(C*(1+u)**4)
        return 5*r-10*T*min(1,3*z)-C*(12*T*(2*z*z if z<Q('.7') else 1)+Q(8,9)*T*T)-30*T*p*p-K*(1-low*z)-M
    def med(t):
        v=4*Q('.55')*t**2+Q(8,9)*t**3 if ed else 3*t*t*(1-t)**2+Q(8,9)*t**3*(1-t)
        return h0/(1+u)**5-h*(1-t)**5-5*p**4-C*v-(K+M)*t
    assert xi+u<Q('.05')
    X=[small(z)for z in [(Q(".205")-b)/A if fixed else xi/(1+u),(Q(".205")-b)/A if fixed else xi+u,Q(1,3),Q('.7'),1]]
    Y=[med(t)for t in [T,xi+u]]
    print('split',E0,A,ed,'h0 floor x1e8',h0*10**8//1,'margins x1e9',[j*10**9//1 for j in X+Y])
    assert min(X+Y)>0
cut('.000015','.845','.039','.0018',False)
cut('.00002','.845','.044','.0019',True)
cut('.00016','.844623','.038','.0018',False,True)
# The deletion and rooted-role checks used in the preceding cut argument.
V=set(range(5))
for i in V:
    N={j for j in V if edge(i,j)}
    U=V-N-{i}
    reached={next(iter(N))}
    for _ in range(4):
        reached|={j for j in V-{i}if any(edge(j,k)for k in reached)}
    assert reached==V-{i}
    if len(N)==2:
        assert edge(*U)
        assert all(any(edge(j,k) for k in N)for j in U)
        assert len({tuple(edge(j,k)for j in U)for k in N})==2
        assert sorted(sum(edge(j,k)for k in N)for j in U)==([1,1]if edge(*N)else[1,2])
        if edge(*N):assert all(sum(edge(j,k)for j in U)==1 for k in N)
    else:
        assert len(N)==3
        j,=U
        k,l=[v for v in N if edge(j,v)]
        w,=N-{k,l}
        assert edge(k,w)!=edge(l,w)
for i,j in combinations(V,2):
    Y=V-{i,j}
    assert any(edge(i,k)and edge(j,l) for k in Y for l in Y if k!=l)
print('Rooted roles and two-matching condition verified.')
