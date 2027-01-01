"""Proof arithmetic and local classifications, without the search software."""
from itertools import combinations, permutations, product
from fractions import Fraction as Q
from collections import Counter
from math import factorial
if not __debug__: raise RuntimeError("use assertions")
V=tuple(range(5))
triples=lambda s:tuple(combinations(sorted(s),3))
M=triples(V)
def iso(p):
    return frozenset(tuple(sorted(p[i]for i in t))for t in ((0,1,2),(0,1,3),(0,1,4),(2,3,4)))
F=set(map(iso,permutations(V)))
assert len(F)==10
def template(A):
    A=set(A)
    red={t for t in M if len(A.intersection(t))in(0,2)}
    blue={t for t in M if len(A.intersection(t))==1}
    return red,blue
def roles(g):
    v=Counter(i for t in g for i in t)
    s={i for i in V if v[i]==3}
    assert len(s)==2 and sorted(v.values())==[2,2,2,3,3]
    return s
def meet_one(R):
    return any(len(set(u)&set(v))==1 for u,v in combinations(R,2))
# Every subset assignment. Label the true spine by degrees in the fixed target.
table=Counter()
for k in range(6):
    for AA in combinations(V,k):
        red,blue=template(AA)
        for g in F:
            pair=roles(g)
            i=len(pair&set(AA))
            R=(red-g)|(blue&g)
            if k==5:
                assert not R;continue
            if k==2 and i==2:
                assert not R
                kind='canonical'
            elif k==2 and i==0:
                assert R==set(triples(set(AA)|pair))
                kind='four'
            elif k==4 and i==1:
                assert R=={tuple(sorted((b,u,v))) for b in set(V)-set(AA) for u,v in combinations(set(AA)-pair,2)}
                kind='triangle'
            else:
                assert meet_one(R)
                kind='pair'
            if AA==V[:k]:table[k,kind]+=1
print('five-point mismatch table',sorted(table.items()))
assert table==Counter({(0,'pair'):10,(1,'pair'):10,(2,'canonical'):1,(2,'four'):3,(2,'pair'):6,(3,'pair'):10,(4,'triangle'):4,(4,'pair'):6})
# Link constraints when the four background vertices have no prescribed errors.
for k in range(5):
    for AA in combinations(V[:4],k):
        A=set(AA);red,blue=template(A);bg=set(triples(V[:4]));pred=[]
        for g in F:
            if (red&bg)-g or (blue&bg)&g:continue
            edges={t[:2]for t in g if 4 in t}
            pred.append(edges)
            if k==4:
                assert sorted(sum(i in e for e in edges)for i in range(4))in([1,1,1,3],[1,1,1,1])
                continue
            assert k in [1,2]
            assert edges=={e for e in combinations(V[:4],2)if (len(set(e)&A)%2)==(k%2)}
        assert len(pred)==(0,1,1,0,10)[k]
print('PASS every 4-vertex background and rooted link role')
# Sign and comparison for the algebraic number.
def poly(x):return 3*sum(x**i for i in range(1,5))-2
x,y=Q(0),Q(1)
for _ in range(180):
    m=(x+y)/2
    if poly(m)<0:x=m
    else:y=m
assert poly(x)<0<poly(y)
lo=10*x*x*(1-y)**3/(1-x**5);hi=10*y*y*(1-x)**3/(1-y**5)
assert Q('.406673951202821604859881')<x<y<Q('.406673951202821604859882')
assert Q('.349324')<Q('.349325904462756324')<lo<hi<Q('.349325904462756325')
print('PASS algebraic isolation, lower endpoint strictly above the seed certificate')
# The whole proof below uses the limiting inequalities on a converging subsequence.
d=Q('.00043');tau=1-d;center=Q('.40667')
gate=Q('.601')**2
ex=Q('.000071');eta=Q('.00173')
assert gate/Q('2.2')<Q('.165')
assert gate*d/Q('2.2')<ex
assert gate*d/Q('1.7')<Q('.0096')**2*tau**2
assert Q('.397') < center-Q('.0096') < center+Q('.0096') < Q('.417')
assert 4*d/tau**4<eta
l,h=map(Q,('.395','.420'))
alpha=lambda a:4*a*(1-a)**3
beta=lambda a:6*a**2*(1-a)**2
assert l>Q(1,4) and h<Q(1,2)
assert Q('.32')<alpha(h)<alpha(l)<Q('.36')
assert Q('.34')<beta(l)<beta(h)<Q('.36')
p2=lambda a:10*a*a*(1-a)**3
assert l<Q(2,5)<h and min(p2(l),p2(h))>Q('.34')
assert h**4<Q('.032') and 5*h**4*(1-h)<Q('.1')
assert min(l*l,2*l*(1-l),(1-h)**2)>Q('.15')
assert min(3*l*l*(1-h),3*l*(1-h)**2,(1-h)**3)>Q('.19')
assert 1-h*h>Q('.82') and 1-l*l<Q('.845')
assert 2*l*(1-l)>Q('.46')
assert l*l+(1-l)**2<Q('.53')
assert min(Q('.32')*s-Q('.36')*s*s for s in (Q('.1'),Q('.8')))>eta
assert Q('.32')-Q('.036')==Q('.284')
assert Q('.845')/Q('.284') < 3
assert 16*Q(1,3)<(Q(10,3)-1)**2
coef=Q('.34')-Q('.36')/5-Q('.032')*Q(10,3)
assert Q('.53')+Q('.5')/Q('1.8')<Q('.81')
assert coef>Q('.16') and Q('.81')/coef<6
D=Q('.0105');assert 6*eta<D
assert tau**2*(Q('.82')-D)>Q('.80')
m=Q('.00052');assert d+ex/Q('.80')<m
assert Q('.397')-m>l and Q('.417')+m<h
D1=Q('.0116');t=Q('.00009')
assert D+2*m<D1 and ex+3*m*D1<t
assert 8*t<eta
assert D1/Q('.46')<Q('.03') and D1/Q('.15')<Q('.08')
assert 16*Q('.08')<(Q('1.4')-3*Q('.08'))**2
assert Q('.81')/(Q('.34')-Q('.36')*Q('.03')-Q('.032')*Q('1.4'))<3
r=Q('.015')
assert 24*t/Q('.15')<r
assert t/Q('.19')<Q('.08')**3
assert r<Q('.125')**2
net=Q('.34')*(1-3*Q('.08')-6*r)-Q('.66')*10*r-Q('.1')*4*Q('.125')
assert net==Q('.0788')
print('PASS two rounds of link repair and global gain at least',net,'times the largest conditional error')
# A separate count of the 7-vertex host classes by Burnside's lemma.
def burnside():
    total=0
    for p in permutations(range(7)):
        unseen=set(triples(range(7)));k=0
        while unseen:
            a=next(iter(unseen));k+=1
            while a in unseen:
                unseen.remove(a);a=tuple(sorted(p[i]for i in a))
        total+=1<<k
    return total
assert burnside()==7013320*factorial(7)
print('PASS Burnside count, 7013320 unlabelled hosts')
