"""Exact all-host verification, with an independent combinatorial encoding.
Only NumPy (to read npz) and Python exact integer arithmetic are required.
"""
import sys,math
from pathlib import Path
import numpy as np
from fractions import Fraction as Q
from itertools import combinations as choose, permutations
from functools import lru_cache
def order(p):
    return tuple(sorted(range(len(p)),key=p.__getitem__))
def perm(p):
    q=order(p)
    return tuple(q.index(i) for i in range(len(q)))
P=tuple(range(7))
ranks={p:i for n in range(1,6) for i,p in enumerate(permutations(range(n)))}
D=tuple(permutations(range(4),2))
target=(1,3,0,2)
@lru_cache(None)
def code(v):return perm(v)
@lru_cache(None)
def pattern(w,I):return code(tuple(w[i]for i in I))
def layouts(n):
    k=(7+n)//2
    dic={}
    offset={1:0,3:1,5:7}[n]
    count=[0]*math.factorial(n)
    for positions in choose(range(k),n):
        for p in permutations(range(k)):
            rank=ranks[pattern(p,positions)]
            dic[positions,p]=(rank+offset,count[rank])
            count[rank]+=1
    assert min(count)==max(count)=={1:96,3:200,5:36}[n]
    def flag(root,extra):
        t=tuple(sorted(root+extra))
        return t,tuple(t.index(j)for j in root)
    def once():
        for r in choose(P,n):
            free=tuple(i for i in P if i not in r)
            for a in choose(free,k-n):
                if free[-1] in a:continue
                b=tuple(i for i in free if i not in a)
                yield flag(r,a),flag(r,b)
    return dic,tuple(once())
def rotate(p):
    return tuple(p.index(6-i) for i in range(7))
def verify(fname,limit=None):
    f=np.load(fname,allow_pickle=False)
    T=2**38
    c=int(f['base'])
    w=f['weight'].tolist()
    assert len(w)==96 and f['weight'].dtype==np.int64
    terms=[layouts(k) for k in (1,3,5)]
    G=[]
    for i,m in enumerate([96]+[200]*6+[36]*120):
        key='G%d'%i
        if key not in f:G.append(None);continue
        assert f[key].shape[0]==m and f[key].dtype==np.int64
        vec=f[key].tolist()
        G.append([[sum(a*b for a,b in zip(s,t)) for t in vec] for s in vec])
    def host(p):
        R={a:pattern(p,a)for i in (4,5,6) for a in choose(P,i)}
        h=12*sum(t==target for t in R.values())*T*c
        d=420*T*c
        for (F,layout),mult in zip(terms,(6,4,20)):
            for (a,r),(b,s) in layout:
                k,i=F[r,R[a]]
                kk,j=F[s,R[b]]
                assert k==kk
                if G[k] is not None:h+=mult*G[k][i][j]
                if mult==6:
                    d+=3*T*(w[i]+w[j])
                    h+=3*T*(w[i]*int(R[b]==target)+w[j]*int(R[a]==target))
        return h,d
    raw={p:host(p)for p in permutations(P)}
    result={}
    for p in raw:
        t=p; h=d=0
        for j in range(4):
            x,z=raw[t];h+=x;d+=z
            t=rotate(t)
        assert t==p and d>0
        result[p]=(h,d)
    val,p=max((Q(h,d),p) for p,(h,d) in result.items())
    print('order 7',len(result),'bound',val,'~',float(val),'at',p)
    print('min denominator',min(b for a,b in result.values()))
    if limit:
        assert val<Q(limit)
        print('PASS',limit)
    return result,1680*T*T
if __name__=='__main__':
    assert __debug__
    verify(*sys.argv[1:])
