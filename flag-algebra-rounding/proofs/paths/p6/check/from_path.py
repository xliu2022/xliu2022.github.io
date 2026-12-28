"""Build the free root and defect profiles by colouring a path in its natural order.
Independent of the masked-path codes in core/. Checks inputs to the vertex bounds.
"""
from collections import Counter,defaultdict
from itertools import combinations,permutations,product
from math import factorial,prod
from pathlib import Path
from sys import argv
import numpy as np

if not __debug__:raise RuntimeError("Assertions must be enabled")
edges={(5*f+i,5*f+(i+1)%5) for f in [0,1]for i in range(5)}|{(i,5+i)for i in range(5)}
edges|={(y,x)for x,y in edges}
def valid(i,j,e):
    return i==j or ((i,j)in edges)==e
def place(labels,skip=()):
    # The positions (0,...,5) always form the path in this file.
    if len(labels)==6:
        yield tuple(labels)
        return
    r=len(labels)
    for i in range(10):
        if all(j in skip or valid(i,a,j+1==r) for j,a in enumerate(labels)):
            yield from place(labels+[i],skip)
def clean():
    return {tuple(sorted(a))for a in place([])}
def root():
    data=set()
    # Reversal permits fixing the distinguished point at positions 0, 1 or 2.
    for rt in range(3):
        def rec(a):
            k=len(a)
            if k==rt:
                rec(a+[-1]);return
            if k<6:
                for i in range(10):
                    if all(x==-1 or valid(i,x,h==k-1) for h,x in enumerate(a)):
                        rec(a+[i])
                return
            C=[a.count(i) for i in range(10)];B=[0]*10
            for i in range(6):
                if abs(i-rt)==1:B[a[i]]+=1
            for i,m in enumerate(C):
                if m<2:continue
                if m==5:assert B[i] in (1,2);continue
                assert B[i]==1
                v=[x for x in range(6) if a[x]==i]
                z=next(x for x in v if abs(x-rt)==1)
                degree=sum(abs(x-z)==1 for x in v)
                if m==2:assert degree==int(not any((i,j) in edges for j in a))
                else:assert degree==1
            data.add((tuple(C),tuple(B)))
        rec([])
    assert len(data)==1140
    ans=set()
    for C,B in data:
        q=0
        if 5 in C:
            if 2 in B:continue
            assert (C,tuple(2*b for b in B))in data
        if C.count(2)==1 and max(C)==2:
            i=C.index(2)
            q=2*i+(1 if any(C[j]>0 and (i,j)in edges for j in range(10))else 2)
        den=(2 if max(C)in(3,4)else 1)*prod(factorial(C[i]-B[i])*factorial(B[i])for i in range(10))
        assert 120%den==0
        ans.add((q,120//den,*C,*B))
    assert len(ans)==1130
    return ans
def file_rows(path):
    return [tuple(map(int,r.split()))for r in path.read_text().splitlines()]
def records(labels):
    # Ordered endpoints of a forced one- or two-edge star, plus free root.
    n=len(labels)+1
    out=defaultdict(set)
    for z in permutations(range(6),n):
        if z[-1]>2:continue
        if any(((0,labels[i])in edges)==(abs(z[0]-z[i])==1) for i in range(1,n-1)):continue
        others=sorted(set(range(6))-set(z))
        opts=[[i for i in range(10)if all(valid(i,c,abs(a-b)==1)
                      for b,c in zip(z,labels))] for a in others]
        code=sum(1<<(j*(j-1)//2+i) for i,j in combinations(range(n),2) if abs(z[i]-z[j])==1)
        for t in product(*opts):
            if not all(valid(t[i],t[j],abs(others[i]-others[j])==1)
                    for i,j in combinations(range(len(t)),2)):continue
            item=tuple(sorted((x,sum(1<<i for i,j in enumerate(z) if abs(a-j)==1))
                         for x,a in zip(t,others)))
            out[code].add(item)
    return out
def stars():
    # A deterministic status is indexed by ten bits for the free root
    # and three for the marked vertices in their respective own groups.
    best=0;allkeys=0
    for j in [1,2,5,6,7]:
        for k in range(1,10):
            for code,items in records([0,j,k]).items():
                allkeys+=1
                score=np.zeros(8192,dtype=np.int64)
                repeated=set()
                for r in items:
                    if r[0][0]==r[1][0]:
                        repeated.add(r[0][0]);continue
                    ix=[]
                    for col,b in r:
                        ix.append((col,(b>>3)&1))
                        for i,t in enumerate([0,j,k]):
                            if col==t:ix.append((10+i,(b>>i)&1))
                            else:assert int((col,t) in edges)==(b>>i&1)
                    score.reshape((2,)*13)[tuple(dict(ix).get(u,slice(None))for u in reversed(range(13)))]+=2
                mult=3 if j!=k and ((j,k)in edges)!=bool(code&4) else 1
                peak=int(score.max())+len(repeated)
                assert peak<=49*mult
                best=max(best,peak//mult)
    assert best==49 and allkeys==313
def run(folder):
    r=file_rows(folder/'terms')
    assert len(r)==1130 and set(r)==root()
    v=file_rows(folder/'back')
    assert v[0]==(17,)
    ix=1
    cases={}
    while ix<len(v):
        j,h,k=v[ix];ix+=1
        r={tuple(zip(a[::2],a[1::2])) for a in v[ix:ix+k]}
        assert len(r)==k
        cases[j,h]=r
        ix+=k
    assert len(cases)==17
    assert cases=={(j,h):t for j in [1,2,5,6,7]for h,t in records([0,j]).items()}
    stars()
    base=clean();assert {(i,)*6 for i in range(10)}<=base
    base-={(i,)*6 for i in range(10)}
    assert len(base)==60 and all(len(set(q))==6 for q in base)
    print('PASS path-order reconstruction: 60 transversals, 1140 profiles, 17 and 313 marked cases.')
if __name__=='__main__':run(Path(argv[1]))
