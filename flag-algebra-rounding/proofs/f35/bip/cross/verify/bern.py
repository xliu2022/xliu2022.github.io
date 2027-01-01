"""Tensor Bernstein control net, with a common omitted positive denominator. Exact integers only."""
from itertools import product
from math import comb,lcm
import numpy as np
import sympy as sy
from functools import lru_cache
Q=sy.Rational
@lru_cache(None)
def power(n,lo,hi):
    cells=[]
    for k in range(n+1):
        cells.append([sum(comb(j,d)*lo**(j-d)*(hi-lo)**d*Q(comb(k,d),comb(n,d))
                          for d in range(min(k,j)+1))for j in range(n+1)])
    a=lcm(*(int(x.q)for row in cells for x in row))
    return np.array([[int(t*a)for t in row]for row in cells],dtype=object)
def core(n,vs):
    g=sy.Poly(n,*vs,domain='QQ')
    scale=lcm(*(int(z.q)for z in g.coeffs()))
    dims=tuple(1+max(0,u) for u in g.degree_list())
    B=np.zeros(dims,dtype=object)
    for a,v in g.terms():B[a]=int(v*scale)
    return B
def transform(B,i,T):
    A=np.moveaxis(B,i,0)
    return np.moveaxis((T@A.reshape(A.shape[0],-1)).reshape(A.shape),0,i)
def box(B,intervals):
    for j,(l,h) in enumerate(intervals):
        B=transform(B,j,power(B.shape[j]-1,Q(l),Q(h)))
    return B
def halve(B,i):
    V=np.moveaxis(B,i,0)
    L=np.empty_like(V);R=np.empty_like(V);n=len(V)-1
    for k in range(n+1):
        L[k]=V[0]*(1<<(n-k));R[n-k]=V[-1]*(1<<(n-k))
        if k<n:V=V[1:]+V[:-1]
    return np.moveaxis(L,0,i),np.moveaxis(R,0,i)
def split(T,d):
    a,b=T[d];m=(a+b)/2
    return T[:d]+[(a,m)]+T[d+1:],T[:d]+[(m,b)]+T[d+1:]
def check(B,T,inside=None,limit=55,strict=True):
    cnt=0;dep=0;skip=0
    q=[(B,[(Q(l),Q(h)) for l,h in T],0)]
    axes=[i for i,n in enumerate(B.shape)if n>1]
    while q:
        U,V,k=q.pop()
        if inside is not None and inside(V):skip+=1;continue
        cnt+=1;dep=max(dep,k)
        a=U.min()
        if a>0 or (not strict and a==0):continue
        corners=U[tuple(slice(None,None,max(n-1,1))for n in U.shape)]
        if k>=limit or (inside is None and (corners.min()<0 or (strict and corners.min()==0))):
            raise ValueError('negative or undecided',cnt,k,[(float(x),float(y))for x,y in V])
        # Choice affects speed only. No certificate ever uses floating point signs.
        m=min(range(len(axes)),key=lambda j:(-(V[axes[j]][1]-V[axes[j]][0]),j))
        d=axes[m]
        if k%3!=2:
            vals=[max(abs(np.diff(U,n=2,axis=i)).ravel(),default=0) for i in axes]
            if max(vals)>0:d=axes[vals.index(max(vals))]
        q.extend((z,t,k+1) for z,t in zip(halve(U,d),split(V,d)))
    return cnt,dep,skip
def prove(name,P,V,T,inside=None,strict=True):
    B=core(P,V)
    print('prove',name,B.shape,check(box(B,T),T,inside,strict=strict),flush=True)
