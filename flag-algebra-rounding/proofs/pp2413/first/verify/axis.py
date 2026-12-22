"""Independent integer verification of one-direction six-point certificates."""
import numpy as np,sys
from fractions import Fraction as F
from itertools import permutations,combinations
from functools import lru_cache
from pathlib import Path
if not __debug__:raise RuntimeError("use assertions")
T=1<<32
@lru_cache(None)
def states(n):
    return sorted((p for k in range(n+1)for p in set(permutations(tuple(range(1,k+1))+(0,)*(n-k)))),
            key=lambda p:(sum(x!=0 for x in p),tuple(i for i,v in enumerate(p)if v),p))
@lru_cache(None)
def rank(a):
    return tuple(0 if x==0 else 1+sum(0<y<x for y in a) for x in a)
def sample(p,S):return rank(tuple(p[i]for i in S))
def prepare():
    P=states(6)
    assert len(P)==1957
    linear=[]
    obj=[]
    ix={p:i for i,p in enumerate(states(5))}
    for p in P:
        linear.append([(1 if x else -1,ix[rank(p[:i]+p[i+1:])])for i,x in enumerate(p)])
        t=[[sample(p,s)for s in combinations(range(6),i)] for i in (2,3,4)]
        x=t[0].count((1,0))
        H=sum(a[2]==0 and all(a[:2])for a in t[1])
        M=sum(a.count(0)==2 and a[2]==0 for a in t[1])
        obj.append((t[2].count((3,1,4,2)), t[2].count((3,1,0,2)), t[1].count((2,0,1)), H,M,x))
    grams=[];dims=[];den=180
    for k in [0,2,4]:
        m=(6+k)//2
        lookup={}
        for pattern in states(k):
            b=len(dims)
            j=0
            for lab in combinations(range(m),k):
                for p in states(m):
                    if sample(p,lab)==pattern:
                        lookup[p,lab]=(b,j)
                        j+=1
            dims.append(j)
        def side(r,u):
            z=sorted((*r,*u))
            return z,tuple(z.index(i) for i in r)
        spl=[]
        for r in combinations(range(6),k):
            f=sorted(set(range(6))-set(r))
            for u in combinations(f[1:],m-k):
                spl.append((side(r,u),side(r,set(f)-set(u))))
        assert den%len(spl)==0
        weight=den//len(spl)
        for h,p in enumerate(P):
            for (a,l),(c,r) in spl:
                b,i=lookup[sample(p,a),l]
                d,j=lookup[sample(p,c),r]
                assert b==d
                grams.append((h,b,i,j,weight))
    return obj,linear,dims,grams
def gram(q,n):
    assert q.dtype==np.int64 and q.shape[0]==n and q.shape[1]<=n and n<=114
    assert (q>=-T*1000).all() and (q<=T*1000).all()
    u=q>>21;v=q-(u<<21)
    a=(u@u.T).astype(object);b=(u@v.T).astype(object);c=(v@v.T).astype(object)
    return (a*(1<<42)+(b+b.T)*(1<<21)+c).tolist()
def verify(f,pre):
    obj,linear,dims,grams=pre
    param=list(map(int,f.stem.split('-')[1:]))
    a,c,t,b,w=(F(v,1000)for v in param)
    assert 0<=a<c<=1 and b>0 and t>0
    alpha=t*(c-a)
    co=[F(16,24*15),alpha*F(16,24*15),-alpha*b*F(8,6*20),-alpha*b*w*F(8,2*3*20),alpha*b*w*(c-a)*F(8,2*3*20),alpha*b*w*a*F(2,15)]
    bias=-alpha*b*w*(c*c+a*a+c*a)/6
    z=np.load(f,allow_pickle=False)
    L=z['links'].tolist()
    assert len(L)==326 and all(type(x)==int for x in L)
    Q=[gram(z['q%d'%i],n)for i,n in enumerate(dims)]
    total=[sum(sig*L[j]for sig,j in items)*30*T for items in linear]
    for h,r,i,j,w in grams:total[h]+=Q[r][i][j]*w
    ub=bias+max(sum(y*x for y,x in zip(co,row))+F(v,180*T*T)for v,row in zip(total,obj))
    out=-(-ub*10**9//1)
    return [*param,int(out)]
if __name__=='__main__':
    pre=prepare()
    for f in sorted(Path('results').glob('axis*.npz'),key=lambda f:tuple(map(int,f.stem.split('-')[1:]))):
        print(*verify(f,pre),flush=True)
