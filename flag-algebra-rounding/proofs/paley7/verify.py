"""Standalone standard-library verification of a Paley tournament certificate."""
import itertools as it
import json
from fractions import Fraction
from pathlib import Path
import sys

def check(t):
    if not t:raise ValueError("Paley certificate fails")

def pd(L):
    # Integer elimination with the previous leading determinant as exact divisor.
    n=len(L)
    check(all(len(row)==n and all(type(x)==int for x in row) for row in L))
    check(L==[list(row) for row in zip(*L)])
    B=[row[:] for row in L]
    v=1
    for k in range(n):
        a=B[k][k]
        check(a>0)
        for i in range(k+1,n):
            for j in range(k+1,n):
                d,r=divmod(B[i][j]*a-B[i][k]*B[k][j],v)
                check(r==0)
                B[i][j]=d
        v=a
    return v

def lift(B,L,n):
    check(len(B)==len(L) and all(len(row)==n and all(type(x)==int for x in row) for row in B))
    C=[[sum(u*v for u,v in zip(row,col)) for col in zip(*B)] for row in L]
    return [[sum(u*v for u,v in zip(row,col)) for col in zip(*C)] for row in zip(*B)]

R=tuple(range(7))
pairs=list(it.combinations(R,2))
pp=list(it.permutations(R))
def matrix(word,n):
    A=[[0]*n for _ in range(n)]
    for j,(x,y) in enumerate(it.combinations(range(n),2)):
        A[x][y]=(word>>j)&1
        A[y][x]=1-A[x][y]
    return A

def value(A,P):
    return sum(A[x][y]<<j for j,(x,y) in enumerate(it.combinations(P,2)))

def orbit(A):
    return {value(A,P) for P in pp}

def rooted(A,x,Y):
    return min(value(A,(x,)+p) for p in it.permutations(Y))
classes=sorted(set(rooted(matrix(w,4),0,(1,2,3)) for w in range(64)))
check(len(classes)==12)
def counts(A,blocks):
    # Choose root labels first, then split the free vertices into unordered sets.
    score=0
    for x in R:
        free=frozenset(R)-{x}
        C={Y:classes.index(rooted(A,x,tuple(Y))) for Y in map(frozenset,it.combinations(free,3))}
        score+=36*sum(blocks[1,0][i][C[free-Y]] for Y,i in C.items())
    for I in it.permutations(R,3):
        L=blocks.get((3,value(A,I)))
        if L is None:continue
        free=frozenset(R)-set(I)
        def flag(Y):
            x,y=Y
            if A[y][x]:x,y=y,x
            return sum((A[j][x]+8*A[j][y])<<i for i,j in enumerate(I))
        C={Y:flag(Y) for Y in map(frozenset,it.combinations(free,2))}
        score+=4*sum(L[i][C[free-Y]] for Y,i in C.items())
    for I in it.permutations(R,5):
        L=blocks.get((5,value(A,I)))
        if L is None:continue
        a,b=(sum(A[j][x]<<i for i,j in enumerate(I)) for x in set(R)-set(I))
        score+=2*L[a][b]
    return score

PAL=[[int((j-i)%7 in (1,2,4)) for j in R] for i in R]
def prime():
    for k in range(2,7):
        for Y in it.combinations(R,k):
            check(any(len({PAL[x][y] for y in Y})==2 for x in set(R)-set(Y)))
    check(Fraction(5040,7**7-7)==Fraction(5,817))
def extensions(tight_words):
    # In word a, bit i means i sends an arc to the additional vertex.
    labels={0:7,127:8}
    for j in R:
        w=sum(PAL[i][j]<<i for i in R)
        for a in (w,w+(1<<j)):labels[a]=j
    check(len(labels)==16)
    good=set()
    for a in range(128):
        G=[row+[(a>>i)&1] for i,row in enumerate(PAL)]
        G.append([1-((a>>i)&1) for i in R]+[0])
        if all(value(G,I+(7,)) in tight_words for I in it.combinations(R,6)):
            good.add(a)
    check(good==set(labels))
    for a,j in labels.items():
        for i in R:
            if i!=j:check(a^(1<<i) not in good)
    print('PASS 128 one-point extensions, 14 copies and 2 exterior roles')

def verify(path):
    prime()
    obj=json.loads(path.read_text())
    d=obj['den']
    check(type(d)==int and d>0)
    blocks={}
    for k,w,B,L in obj['blocks']:
        check(k in (1,3,5) and type(w)==int and 0<=w<1<<(k*(k-1)//2))
        check((k,w) not in blocks)
        pd(L)
        blocks[k,w]=lift(B,L,{1:12,3:64,5:32}[k])
    print('PASS',len(blocks),'positive definite compressed blocks')
    hosts=obj['hosts']
    seen=bytearray(1<<21)
    target=value(PAL,R)
    tight=set()
    tight_words=set()
    margin=None
    winners=0
    for i,h in enumerate(hosts):
        check(type(h)==int and 0<=h<1<<21 and not seen[h])
        A=matrix(h,7)
        group=orbit(A)
        for code in group:seen[code]=1
        ispal=target in group
        winners+=ispal
        slack=(5-817*ispal)*d-817*counts(A,blocks)
        check(slack>=0)
        if not slack:
            tight.add(i)
            tight_words.update(group)
        else:margin=slack if margin is None else min(margin,slack)
    check(all(seen) and winners==1 and len(hosts)==456 and len(tight)==152)
    print('PASS',len(seen),'labelled words,',len(hosts),'orbits,',len(tight),'tight')
    print('Minimum positive slack',Fraction(margin,817*d))
    print('PASS exact inducibility 5/817')
    extensions(tight_words)
    return hosts,tight,blocks
if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('paley7.json'))
