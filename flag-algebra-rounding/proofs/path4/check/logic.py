"""Path identities and rational margins of the proof. Run after both Gram checks."""
import itertools as it
from fractions import Fraction as R
from pathlib import Path
def r(x):return R(str(x))
if not __debug__:raise ValueError('enable assertions')
def rel(i,j):return int((i+1)%5==j)+2*int((j+1)%5==i)
arcs=list(it.combinations(range(4),2))
def hit(a):
    edges={(i,j)if state==1 else(j,i)for (i,j),state in zip(arcs,a) if state}
    if len(edges)!=3:return 0
    cur=set(i for i,j in edges)-set(j for i,j in edges)
    if len(cur)!=1:return 0
    x=cur.pop();used={x}
    for step in range(3):
        z=[j for i,j in edges if i==x]
        if len(z)!=1 or z[0]in used:return 0
        x=z[0];used.add(x)
    return 1
P=set(a for a in it.product(range(3),repeat=6)if hit(a))
assert len(P)==24
def choices(i,j):
    if i==j:return (0,1,2)
    return (rel(i,j),)
def possible(i,j,k,l):
    return it.product(choices(i,k),choices(i,l),choices(j,k),choices(j,l),choices(k,l))
labels=0
for x in it.product(range(3),repeat=4):
    matches=[i for i in range(5)if all(v in choices(i,j)for j,v in enumerate(x))]
    assert len(matches)<=1 and not(matches and len(set(x))==1)
    labels+=len(matches)
assert labels==13
assert min(sum(rel(i,k)!=rel(j,k) for k in range(5)if k not in (i,j))for i,j in it.combinations(range(5),2))==2
for y in it.product(range(5),repeat=4):
    if len(set(y))==1:continue
    for q in it.product(*(choices(y[i],y[j])for i,j in arcs)):
        assert bool(hit(q))==(len(set(y))==4)
# Two others in one colour plus a singleton in a different colour
for h in range(3):
    words=[x[:4]for x in P if x[-2:]==(h,h)]
    if h:assert not words
    else:assert set(words)=={(1,0,2,1),(0,1,2,2),(2,0,1,2),(0,2,1,1)}
# Compatible words after fixing the first two vertices and changing their relation
def projection(j,wrong):
    got={}
    for k in range(5):
        for l in range(k,5):
            z={x for x in possible(0,j,k,l)if (wrong,)+x in P}
            if z:got[k,l]=z
    return got
assert projection(1,2)=={}
assert projection(1,0)=={(0,2):{(1,0,2,1,0)},(1,4):{(1,2,2,0,0)}}
assert projection(2,1)=={(0,0):{(0,2,0,0,1),(2,0,0,0,2)},(0,2):{(2,0,0,1,0)},(0,3):{(2,0,0,1,0)},(2,2):{(0,0,0,1,2),(0,0,1,0,1)},(2,4):{(0,2,1,0,0)}}
assert projection(2,2)=={(0,0):{(1,0,0,0,1),(0,1,0,0,2)},(0,2):{(1,0,0,2,0)},(2,2):{(0,0,0,2,1),(0,0,2,0,2)}}
# If exactly one of z,t is affected, say z, and only xz is wrong
def impacts(j,h):
    ans={}
    for k in range(1,5):
        for x in range(3):
            if x==rel(0,k):continue
            out=[]
            for b in choices(j,k):
                total=0
                for l in range(5):
                    def loss(t):
                        u,v,s=t
                        def f(a,c):return int((a,c,u,b,v,s)in P)
                        return f(rel(0,j),rel(0,k))-f(h,rel(0,k))-f(rel(0,j),x)+f(h,x)
                    total+=max([0]+[loss(z)for z in it.product(choices(0,l),choices(j,l),choices(k,l))])
                out.append(total)
            ans[k,x]=max(out)
    return ans
for j,h in ((1,0),(1,2),(2,1),(2,2)):
    a=impacts(j,h)
    assert max(a.values())<=5
    if (j,h)==(2,1):assert a[2,1]==0 and a[3,2]<=2
    print('pair',0,j,'state',h,'damage factors',a)
print('PASS oriented patterns')
base=Path(__file__).resolve().parent.parent/'data'
L=R(6,31);U=r('0.1935518452169');Ug=r('.193552')
def read(name):
    with (base/name).open() as f:
        d,m,a,b,t,*v=map(int,f.read().split()[:12])
        return R(a,b),[R(x,t)for x in v]
upper,wt=read('full2-gram.txt')
assert wt==[1]+[0]*6 and L<upper<U<Ug
cost,wt=read('a3-local.txt')
assert wt==[0,1,R(1,500),1,R(2,25),5,0]
a=r('.000146711')
assert cost/L<a
c=r('.073356')
assert 500*a<c
assert (L-3*a-3*c*c)*20>3+6*c
c=r('.0006')
assert 20*a/5<c and (L-3*a-3*c*c)*16>3+6*c
m=r('.00047');tau=1-m
assert a*R(16,5)<m
S=r('.000368')
assert a*R(5,2)/tau**2<S
V=r('.201')
assert 12*V**2>S and r('.02')**2>S
assert 6*(4*V**3-V*S-S*r('.02')/3)>(Ug+3*a)/tau**3
assert L-3*m>r('.1921')
d=r('.054')
assert r('.216')/4==d
assert tau*(2*r('.196')-d)>R(1,3)
assert tau*r('.196')-m>r('.195') and d+m<r('.055')
E=r('.000147')
assert 2*d*R(16,5)<1 and a+m*m<E
lo=r('.197');u=r('.20075')
assert 1-4*u==lo
assert R(9,8)*(1-r('.22'))**2>3*Ug*r('.22')**2
assert R(3,8)*(1-u)**3+Ug*u**3+3*E+r('.062')*E/r('.195')<L
D=r('.0236');lin=r('.0091')
assert 4*D>lin and (2*D-lin)*D>6*E
for x,k in [('.0255','.041'),('.036','.033'),('.045','.023')]:assert r(x)*r(k)>6*E
assert 6*(u*u-lo*lo)<r('.009')
assert 24*3*lo*lo>12*Ug*u*u
loss=6*r('.009')*E+24*D*E+6*E*E
assert loss<r('.00009133')
H=r('.000134')
assert lo**3*L-loss/lo-6*E>H
eta=r('.0174')
assert H-lin**2/8>2*u*eta**2
assert 2-8*u>0 and 4*(2-8*u)*H>lin**2
common=8*D*D+2*E
assert 5*u>=1
delgap=6*lo*lo-4*u*u-(10*u-4*lo)*2*D-common
revgap=6*lo*lo-2*u*u-20*u*D-common
twogap=6*lo*lo-6*u*u+2*(2*lo-u)*(lo/2+eta)+R(3,2)*(lo/2)**2-8*u*D-common
lastgap=6*lo*lo-6*u*u+4*(2*lo-u)*eta+2*eta**2-common
for g in [delgap,revgap,twogap,lastgap]:assert g>0
print('strict pair margins',delgap,revgap,twogap,lastgap)
print('PASS seed header and all arithmetic implications')
