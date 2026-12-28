"""Second derivation of all signed Taylor tables.
No import of the verifier in core/. Use sets of possible induced paths and projections
to prescribed same-label pairs, Bernstein coefficients by *degree elevation*, and
permanents of submatrices for the dual tensor norms. All large arithmetic uses Python ints.
"""
import os,sys,itertools,multiprocessing
from pathlib import Path
from functools import lru_cache
from math import isqrt,prod,comb,factorial,lcm
from fractions import Fraction
import numpy as np
from from_path import edges as adj
from itertools import combinations as subsets,permutations,combinations_with_replacement as multi,product

if not __debug__:raise RuntimeError("Run with assertions")
pairs=tuple(subsets(range(6),2))
def edge(i,j):return (min(i,j),max(i,j))
def p6(r):return frozenset(edge(i,j)for i,j in zip(r,r[1:]))
paths=tuple(p6(r) for r in permutations(range(6)) if r[0]<r[-1])
assert len(paths)==len(set(paths))==360
empty=frozenset()
def options(l,r):
    # 'cross' fixes all cross edges except among roots.
    variable=frozenset((a,b)for a,b in pairs if b<r and l[a]!=l[b])
    inside=frozenset((a,b)for a,b in pairs if l[a]==l[b] and a<r)
    test=frozenset((a,b) for a,b in pairs if b>=r and l[a]!=l[b])
    ideal=frozenset((a,b) for a,b in pairs if (l[a],l[b])in adj)
    wanted=test&ideal
    out={}
    for p in paths:
        if p&test!=wanted:continue
        J=(p^ideal)&variable
        marked=set(itertools.chain.from_iterable(J))
        pattern=p&inside
        out.setdefault(J,set()).add(frozenset(e for e in pattern if not marked.isdisjoint(e)))
    assert ((empty in out)==(len(set(l))==6 and ideal in paths))
    return out,sorted(inside)
@lru_cache(None)
def factor(t,b):
    # q^b(1-q)^(t-b) from degree t to degree 12
    return tuple(Fraction(comb(12-t,h-b),comb(12,h))if b<=h<=12-t+b else Fraction() for h in range(13))
def collect(roots,X):
    r=len(roots);diag= r==3 and roots[1]==roots[2]
    target=frozenset(X)
    factor_num=1 if r==2 else 12 if len(X)==3 else 4
    all_terms=[];mult=1
    for tail in multi(range(10),6-r):
        l=roots+tail
        opt,same=options(l,r)
        if not opt:continue
        denom=factor_num*prod(factorial(tail.count(i))for i in set(tail))
        def val(J,F):
            marks=set(itertools.chain.from_iterable(J))
            v=frozenset(e for e in F if not marks.isdisjoint(e))
            return int(v in opt.get(frozenset(J),()))
        for state in product([0,1],repeat=len(same)):
            F={p for p,b in zip(same,state) if b}
            u0=int(empty in opt)
            if r==2:h=u0-val(target,F)
            else:
                h=val(target,F)-u0+sum(u0-val([e],F)for e in X)
                if diag and len(set(tail))<len(tail):
                    assert h<=0;continue
                h=max(4*h,3*h)
            if not h:continue
            funcs=[]
            for a,id in enumerate(roots[:1]if diag else roots):
                count=sum(u==a and b>=r for u,b in F)
                funcs.append(factor(tail.count(id),count))
            if diag:
                funcs.append(tuple(map(int,((1,2)not in F,(1,2)in F))))
                if roots[1] in tail:
                    ix=r+tail.index(roots[1])
                    funcs.extend(tuple(map(int,((a,ix)not in F,(a,ix)in F)))for a in [1,2])
                else:funcs.extend([(1,1),(1,1)])
            nums=[];d=denom
            for f in funcs:
                den=lcm(*(x.denominator for x in f))
                nums.append(np.array([int(x*den)for x in f],dtype=object));d*=den
            mult=lcm(mult,d)
            all_terms.append((tail,nums,h,d))
    return all_terms,mult
# Recover the inverse directly by solving for a column on the zero-sum space.
@lru_cache(None)
def inverse():
    HH=[s for s in subsets(range(10),6)if frozenset((i,j)for i,j in pairs if (s[i],s[j])in adj)in paths]
    assert len(HH)==60
    a=[[Fraction(-50*sum(i!=j and i in p and j in p for p in HH),209) for j in range(10)]+[Fraction(1)]+
       [Fraction(60000*int(i==j))for j in range(10)]for i in range(10)]
    a.append([Fraction(1)]*10+[Fraction(0)]*11)
    for k in range(11):
        p=next(i for i in range(k,11)if a[i][k]);a[k],a[p]=a[p],a[k]
        a[k]=[x/a[k][k]for x in a[k]]
        for i in range(11):
            if i!=k:
                f=a[i][k];a[i]=[x-f*y for x,y in zip(a[i],a[k])]
    assert all(v.denominator==1 for x in a[:10]for v in x[11:])
    return tuple(tuple(map(int,x[11:]))for x in a[:10])
@lru_cache(None)
def permanent(l,r):
    z=inverse()
    return sum(prod(z[i][j]for i,j in zip(l,a))for a in permutations(r))
@lru_cache(None)
def inner(l,r,k):
    return sum(permanent(a,b) for a in subsets(l,k)for b in subsets(r,k))
def audit(args):
    j,k,tri=args
    if k==0:
        roots=(0,j);wrong=[(0,1)]
        saved=S[j-1]
    elif j==k:
        roots=(0,j,k);wrong=[(0,1),(0,2)]
        saved=D[j-1]
    else:
        roots=(0,j,k);wrong=[(0,1),(0,2)]+([(1,2)]if tri else [])
        saved=T[j-1,k-1,tri]
        assert np.array_equal(saved,T[k-1,j-1,tri].swapaxes(1,2))
    terms,mult=collect(roots,wrong)
    if not terms:
        assert not saved.any()
        return saved.size//14
    tails=sorted({t for t,f,h,d in terms})
    matrix=np.zeros((*saved.shape[:-1],len(tails)),dtype=object)
    for tail,f,h,d in terms:
        v=np.array(h*(mult//d),dtype=object)
        for vec in f:v=np.multiply.outer(v,vec)
        matrix[...,tails.index(tail)]+=v
    flat=matrix.reshape(-1,len(tails))*10000
    rows=saved.reshape(-1,14)
    a=flat.sum(axis=1)
    const=a//mult if k==0 else -((-a)//mult)
    assert np.array_equal(const,rows[:,0])
    g=np.array([[q.count(i)for i in range(10)]for q in tails],dtype=object)
    assert np.array_equal((flat@g)//mult,rows[:,4:])
    for n in range(2,7-len(roots)):
        norm=np.array([[inner(x,y,n)for y in tails] for x in tails],dtype=object)
        d=mult**2 * factorial(n)*60000**n
        a=((flat@norm)*flat).sum(axis=1)
        assert min(a)>=0
        assert all(int(y)**2*d>=x and (int(y)==0 or (int(y)-1)**2*d<x) for x,y in zip(a,rows[:,n-1]))
    if k:assert not rows[:,3].any()
    return len(rows)
def run(path):
    global S,D,T
    S=np.fromfile(path/'single.bin',dtype='i4').reshape(9,13,13,14)
    D=np.fromfile(path/'diag_75.bin',dtype='i4').reshape(9,13,2,2,2,14)
    T=np.fromfile(path/'triple_75.bin',dtype='i4').reshape(9,9,2,13,13,13,14)
    jobs=[(j,0,0)for j in range(1,10)]+[(j,j,0)for j in range(1,10)]
    jobs+=[(j,k,a)for j,k in subsets(range(1,10),2)for a in range(2)]
    with multiprocessing.get_context("fork").Pool(min(10,int(os.getenv('P6_WORKERS','6'))))as p:
        v=p.map(audit,jobs,chunksize=1)
    print('PASS independent signed polynomials and tensor norms,',sum(v),'rows,',14*sum(v),'integers, plus reflected cases.')
if __name__=='__main__':run(Path(sys.argv[1]))
