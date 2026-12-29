"""Rooted monomials from the earlier joint counting lemma. Integral coefficients in sixths."""
import sys
from pathlib import Path
J=Path(__file__).resolve().parents[2]/'global'/'joint'
sys.path.insert(0,str(J))
from verify_row import price,root,adj,V,prepare,P5,code,path,combinations,isqrt
from collections import Counter
from fractions import Fraction as Q
from math import prod,factorial
from functools import lru_cache
if not __debug__: raise RuntimeError("enable assertions")

def mon(b,price,T,lab,pre,repeat=True):
    N,P,A,R=pre
    base=Counter()
    def add(D,v,mask,w):
        D[tuple(sorted(v))]+=w
        s=mask&b
        while s:
            z=s&-s;s-=z
            D[tuple(sorted(v+(z.bit_length()-1,)))]+=w
    for v,mask,k,common in P:
        if b&mask==k:add(base,v,common,6)
    for v,mask in A:
        if b&mask==mask:base[v]+=6
    if not repeat:return base
    choices=[]
    for i,row in enumerate(R):
        D=(Counter(),Counter())
        for v,mask,k,common,w in row:
            if b&mask!=k:continue
            if w==2:
                c=code(v)+64+256*(b>>v[2]&1)+512*(b>>v[3]&1)
                e=int(c not in P5)
                assert c+e in P5 and c+1-e not in P5
                add(D[e],v,common,6)
            else:
                for e in range(int(v[2]!=i),2):add(D[e],v,common,3)
        if price or T[lab[b^(1<<i)]]:
            for e in [0,1]:add(D[e],(i,i,i,i),N[i],1)
        else:assert not any(D)
        choices.append(D)
    return base,choices

@lru_cache(None)
def weight(m):
    return prod(factorial(x) for x in Counter(m).values())

@lru_cache(None)
def subsets(t):
    return [s for j in range(0,len(t)+1) for s in combinations(t,j)]

def taylor(M):
    # Expanded coefficients at w=1, then cap each homogeneous part on zero-sum unit sphere.
    D={}
    for t,v in M.items():
        if v:
            for s in subsets(t):
                D[s]=D.get(s,0)+v
    a=D.get((),0)
    g=[D.get((i,),0)for i in V]
    q=[0]*20
    f=[0]*6
    for s,v in D.items():
        if len(s)<2:continue
        if len(s)==2:q[s[0]]+=v;q[s[1]]+=v
        f[len(s)]+=v*v*weight(s)
    # Frobenius norm of projected Hessian/two
    c2=2*f[2]-(sum(x*x for x in q)*40-sum(q)**2)//400
    return (a,isqrt(sum(x*x for x in g)-sum(g)**2//20)+1,isqrt(c2)//2+1,*[isqrt(f[j]//factorial(j))+1 for j in (3,4,5)])

def difference(A,B):
    return {s:A.get(s,0)-B.get(s,0) for s in set(A)|set(B)}
def tilt(D,k):return {s:v*(500 if len(s)==4 else k)for s,v in D.items()}
def charge(x,y):
    N=10**6
    return 0 if not x else N if not y else (N*y+x+y-1)//(x+y)
def select(T,lab,k):
    # The twenty numerators prescribe a convex combination of legal rows.
    D=price('20-1')
    pre=prepare()
    labels={}
    for line in Path(__file__).with_name('labels.txt').read_text().splitlines():
        b,*m=map(int,line.split())
        assert len(m)==20 and sum(m)==20 and min(m)>=0
        labels[b]=m
    L=[mon(a,0,T,lab,pre,False)for a in pre[0]]
    assert all(sum(v for t,v in C.items() if len(t)==4)==630*6 and sum(v for t,v in C.items() if len(t)==5)==216*6 for C in L)
    U=(1<<20)-1
    for b,c in T.items():
        assert (D[b]==0)==(c==0)
        if not c or b==U:continue
        base,choices=mon(b,c,T,lab,pre)
        M={s:-v*20*10**12 for s,v in tilt(base,k).items()}
        z=[]
        for i,(A,B) in enumerate(choices):
            nb=lab[b^(1<<i)]
            w,other=[charge(D[p] if p!=U else 0,D[q] if q!=U else 0)for p,q in [(b,nb),(nb,b)]]
            assert w+other>=10**6
            w*=w*20
            A=tilt(A,k); B=tilt(B,k)
            if sum(A.values())<sum(B.values()):A,B=B,A
            for t,v in A.items():M[t]=M.get(t,0)-w*v
            z.append(tuple(w*x for x in taylor(difference(B,A))))
        for j,l in enumerate(labels[b]):
            if l:
                for s,v in L[j].items():
                    M[s]=M.get(s,0)+v*(500 if len(s)==4 else k)*l*10**12
        yield b,taylor(M),z
