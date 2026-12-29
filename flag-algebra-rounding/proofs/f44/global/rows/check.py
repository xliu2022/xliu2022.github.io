from extension import *
from itertools import product
import sys
def shape():
    c=Counter()
    for r in range(5):
        S=[i for i in range(5) if i!=r]
        for u in product(range(4),repeat=4):
            if any(v>1+max(u[:i],default=-1)for i,v in enumerate(u)):continue
            B=[[k for k,j in zip(S,u) if j==v]for v in range(max(u)+1)]
            def edge(i,j):return abs(i-j)==1
            # P5 minus the root has connected complement.
            if len(B)==2: assert any(not edge(i,j)for i in B[0]for j in B[1])
            if any(len({edge(i,j)for i in A for j in D})>1 for A,D in combinations(B,2)):continue
            for A in B:
                if len(A)>=2: assert len({edge(r,j)for j in A})==2
            pat=tuple(sorted(map(len,B),reverse=True));c[pat]+=1
            if pat==(3,1):
                A,D=sorted(B,key=len,reverse=True)
                assert not edge(A[0],D[0]) and edge(r,D[0]) and sum(edge(r,j)for j in A)==1
            if pat==(2,2): assert not edge(B[0][0],B[1][0])
    assert set(c)=={(4,),(3,1),(2,2),(2,1,1),(1,1,1,1)}
    print('compatible patterns',c)
def check(folder,cone):
    file=folder/('cone.txt' if cone else 'path.txt')
    P=dict(tuple(map(int,r.split())) for r in file.read_text().splitlines())
    n=0;slack=10**6;zero=0
    for b,gap,nxt,C in inequalities(cone):
        v=P[b]
        assert (v==0)==(not gap) and v>=0
        cost=0
        for j,c in zip(nxt,C):
            w=P[j]
            if w+v:
                cost+=c*(0 if not v else 1 if not w else Q(w,w+v))**2
            else:assert not c
        if gap:
            slack=min(slack,gap-cost)
        else:
            assert cost==0;zero+=1
        n+=1
    assert n==len(P)==1310 and slack>=10
    print(file.name,n,'orbits, exact minimum slack exceeds',Q(int(slack*10000),10000),'except',zero,'tight orbits')
if not __debug__:raise RuntimeError('enable assertions')
shape()
for cone in (False,True):check(Path(sys.argv[1]) if len(sys.argv)>1 else R,cone)

# Regularity, first-order and stability constants.
A=[0]*20;C=0
for s in combinations(V,5):
    if path(s):
        for i in s:A[i]+=1
        C+=sum(all(adjacent(i,j)for j in s)for i in V)
assert A==[630]*20 and C==720 and all(len(adj[i])==9 for i in V)
assert h*20**5==120*2520+20*h
assert g*20**6==720*C+20*g+6*20*9*h
def der(t):
    z=1-t
    return 5*t**4*z-alpha*t**5-5*z**4*t+alpha*z**5
x=Q('.8446227');X=Q('.8446228');y=1-X;Y=1-x
assert der(x)>0>der(X)
# f(x)+f(1-x) divided by 6h, as a cubic in z=x(1-x)
# = (g/6h)*(1-6z+9z²-2z³)+z*(1-4z+2z²)
assert -8+3*g/h+Q(12,4)<0
assert 1-8*Q(1,4)+6*Q(1,16)+g/(6*h)*(-6+18*Q(1,4)-6*Q(1,16))<0
a=5*y**4*x-alpha*Y**5;b=5*Y**4*X-alpha*y**5
c=5*x**4*y;d=5*y**4*x
k=Q('.00022')
assert a*h>k and c*h/2>Q('.018') and d*h>k
assert c*h*h/4-b*h>k
assert Q('0.0003')<=10*Q(24,20**4)/5
assert 4*Q(5,4)**3+1<9 and Q('0.0003')*9*Q(5,4)<10*24
assert k*Q('0.0003')/h>Q('6.9e-7') and k/2>Q('6.9e-7')
eta=Q('1e-7'); e=10*eta
p=Q('.995');r=Q('.000056');s=Q('.00457')
assert e/k<1-p
assert e/(p*Q('.018'))<r and e/(p*k)<s
assert x**4*p*h>2*(4*(X*s+Y*r)+6*eta)
assert min(x*(1-s-Q(9,19)),y*(1-r-Q(9,19)))>Q('.08')
assert eta/Q('.08')==Q('.00000125')
assert 6*(y-Q('.00000125'))/(X+Q('.00000125'))>Q('1.1')
print('exact position, one-root stability, and cut rigidity constants verified')
mu=Q('.00000125')
assert Q('1.05')*mu/(y-mu)<Q('9e-6')
assert (eta+2*(X+mu)*mu)/(x-mu)**2<Q('3.2e-6')
assert x*(1-s-Q(9,19))>Q('.43')>Q('.32')>2*(Y+mu)
assert eta/(y-mu)**2<Q('4.2e-6')
assert 6*20*9==54*20
print('inside thresholds and tail recurrence verified')
