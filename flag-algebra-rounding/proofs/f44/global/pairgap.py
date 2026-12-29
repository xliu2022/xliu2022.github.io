"""Conditional pair probabilities at the balanced iterated J(6,3).
The first two slots are fixed standard addresses with distinct first letters.
At most one fixed suffix in each block, so the recursive law there is ordinary.
"""
from functools import cache
from itertools import combinations, permutations
from fractions import Fraction as Q
assert __debug__
T=list(combinations(range(6),3))
A=[[int(len(set(a)&set(b))==2) for b in T] for a in T]
def partitions(n,k):
    if n==k:
        yield tuple(range(k))
        return
    for c in partitions(n-1,k):
        for a in range(max(c)+2):yield c+(a,)
@cache
def extensions(k,rep,graph):
    n=len(graph)
    if k==1 and n==1:return 20
    base=(0,rep) if k==2 else (0,)
    def go(cur):
        i=len(cur)
        if i==n:return 1
        return sum(go(cur+(a,)) for a in range(20) if a not in cur and all(A[a][b]==graph[i][j] for j,b in enumerate(cur)))
    # first two edges left unconstrained, as we force the pair
    return go(base)*(20 if k==1 else 1)
@cache
def prob(B,rep=-1):
    n=len(B);k=1 if rep<0 else 2
    if n==1:return Q(1)
    if n==2:return Q(9 if B[0][1] else 10,19) if rep<0 else Q(1)
    p=Q()
    for c in partitions(n,k):
        m=max(c)+1
        if m==1:continue
        I=[tuple(j for j,x in enumerate(c) if x==i) for i in range(m)]
        graph=tuple(tuple(B[i[0]][j[0]] for j in I) for i in I)
        if any(c[i]!=c[j] and B[i][j]!=graph[c[i]][c[j]] for i,j in combinations(range(n),2)):continue
        w=extensions(k,rep,graph)
        if not w:continue
        for ii in I:
            if len(ii)>1:
                w*=prob(tuple(tuple(B[i][j] for j in ii) for i in ii))
        p+=w
    return p/(20**n-20 if k==1 else 20**(n-2))
def pair(n,rep):
    answer=[Q(),Q()]
    for v in permutations(range(n)):
        if v.index(0)>v.index(4):continue
        B=tuple(tuple(int(i!=j and (i==5 or j==5 or abs(i-j)==1)) for j in v) for i in v)
        # Only the edge on the two actual roots is forced. Another point
        # in either root class sees the ordinary top edge to the other class.
        true_edge=A[0][rep]
        ordinary=tuple(tuple(true_edge if {i,j}=={0,1} else B[i][j] for j in range(n)) for i in range(n))
        answer[B[0][1]]+=prob(ordinary,rep)
    b=A[0][rep]
    return answer[b]-answer[1-b]
assert all(sum(r)==9 for r in A)
assert min(sum(A[i][k]!=A[j][k] for k in range(20) if k not in (i,j)) for i,j in combinations(range(20),2))==8
expected=[(Q(307338084,2526684125),Q()),(Q(47829423,1010673650),Q(-4280421,2021347300)),(Q(3,125),Q(274329,38095000))]
for t in (0,1,2):
    rep=next(i for i,v in enumerate(T) if len(set(v)&set(T[0]))==t)
    a=pair(5,rep);b=pair(6,rep)
    margin=min(10*a,10*a+15*Q(10,11)*b)
    print(t,a,b,margin,float(margin),flush=True)
    assert margin>=Q(6,25) and (a,b)==expected[t]
h=Q(720,7619);g=Q(197523360,24380792381)
print('row margin',float((5-6*Q(10,11)*(1-g/h))*Q(3,10000)))
assert (5-6*Q(10,11)*(1-g/h))*Q(3,10000)>Q(3,10**6)
