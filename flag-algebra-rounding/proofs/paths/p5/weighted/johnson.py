"""Integer certificate. Python 3.10 or newer, standard library only.
Run python johnson.py, with johnson.json alongside it. See johnson.md.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement as cwr, permutations
from math import factorial, prod, isqrt
from pathlib import Path
import json

V=range(20)
triples=list(map(frozenset,combinations(range(6),3)))
idx={t:i for i,t in enumerate(triples)}
def path(s):
    if len(set(s))!=5:return False
    nbr={i:{j for j in s if len(triples[i]&triples[j])==2} for i in s}
    if sorted(map(len,nbr.values()))!=[1,1,2,2,2]:return False
    seen={s[0]}
    for _ in range(4):
        seen|=set().union(*(nbr[i] for i in seen))
    return len(seen)==5

def group():
    for p in permutations(range(6)):
        g=tuple(idx[frozenset(p[i] for i in t)] for t in triples)
        yield g
        yield tuple(idx[frozenset(range(6))-triples[i]] for i in g)
G=list(group())

def orbits(n):
    table={}
    reps=[]
    for x in cwr(V,n):
        if x in table:continue
        for g in G:
            y=tuple(sorted(g[i] for i in x))
            if y in table:assert table[y]==x
            table[y]=x
        reps.append(x)
    return reps,table

def posdef(M,margin):
    # An integer decomposition scale^2 M = LL^T + R. Check R by
    # strict diagonal dominance, without assuming anything about L.
    n=len(M)
    scale=10**10
    L=[]
    for i in range(n):
        row=[]
        off=0
        for j in range(i):
            q=scale**2*M[i][j]-sum(row[k]*L[j][k] for k in range(j))
            u=q//L[j][j]
            row.append(u)
        q=scale**2*(M[i][i]-margin)-sum(u*u for u in row)
        assert q>0
        row.append(isqrt(q))
        L.append(row)
    diag=[0]*n
    for i in range(n):
        for j in range(i+1):
            r=scale**2*M[i][j]-sum(L[i][k]*L[j][k] for k in range(j+1))
            if i==j:diag[i]+=r
            else:
                diag[i]-=abs(r)
                diag[j]-=abs(r)
    assert min(diag)>0

def block(q,w,den):
    n=len(w)
    assert len(q)==n*(n-1)//2 and all(type(t) is int for t in q)
    B=[[0]*n for _ in range(n)]
    it=iter(q)
    for i in range(n):
        for j in range(i):
            B[i][j]=B[j][i]=next(it)
    for i in range(n):B[i][i]=-sum(B[i])
    assert all(sum(row)==0 for row in B)
    assert B==list(map(list,zip(*B)))
    M=[[n*B[i][j]-156*den*(n*int(i==j)-1) for j in range(n-1)] for i in range(n-1)]
    posdef(M,den//100)
    return B

def target(x):
    # Coefficient of x^x in sum(x) times the degree-five gap.
    ans=0
    for i in range(6):
        if i and x[i]==x[i-1]:continue
        s=x[:i]+x[i+1:]
        if len(set(s))>1:
            ans+=720//prod(factorial(z) for z in Counter(s).values())-7619*int(path(s))
    return ans

def check():
    D,data=json.loads(Path(__file__).with_name("johnson.json").read_text(encoding='utf8'))
    assert D==508800000
    assert len(G)==len(set(G))==1440
    assert sum(path(s) for s in combinations(V,5))==2520
    pairs,tab2=orbits(2)
    roots=[x for x in pairs+orbits(4)[0] if len(set(x))>1]
    assert [Counter(tab2.values())[p] for p in roots[:3]]==[90,90,10]
    assert len(roots)==len(data)==34
    reps,tab=orbits(6)
    assert len(tab)==177100 and len(reps)==272
    lhs=Counter()
    for s in cwr(V,6):lhs[tab[s]]+=D*target(s)
    rhs=Counter()
    for r,q in zip(roots,data):
        W=list(cwr(V,(6-len(r))//2))
        B=block(q,W,D)
        for i,a in enumerate(W):
            for j,b in enumerate(W):
                rhs[tab[tuple(sorted(r+a+b))]]+=B[i][j]
    assert all(lhs[s]==rhs[s] for s in reps)
    print("2520 induced paths; 34 positive definite restrictions, margin 156;")
    print("177100 monomials in 272 orbits checked. PASS.")
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    check()
