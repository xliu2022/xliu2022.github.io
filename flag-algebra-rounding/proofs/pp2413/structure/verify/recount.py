"""Separate verification using ordered splits, inverse Lehmer indices and integer products."""
import sys
from itertools import combinations,permutations,combinations_with_replacement
from math import factorial,comb
import numpy as np
from fractions import Fraction
if not __debug__:raise RuntimeError('retain assertions')
T=1<<38;E=10**9;lo=104739955;hi=104769000
def rank(p):
    v=np.zeros(p.shape[:-1],dtype=int)
    for i in range(p.shape[-1]):
        v=v*(p.shape[-1]-i)+(p[...,i,None]>p[...,i+1:]).sum(axis=-1)
    return v
def perm(n):return np.array(list(permutations(range(n))),dtype=int)
def rotmax(g,P,z=None):
    # clockwise
    n=P.shape[1]
    a=rank(n-1-np.argsort(P,axis=1))
    if z is not None:a+=factorial(n)*P[np.arange(len(P)),z]
    assert np.array_equal(a[a[a[a]]],np.arange(len(P)))
    return max(g+g[a]+g[a[a]]+g[a[a[a]]])
def gram(f,key,n):
    F=f[key].astype(object) if key in f else np.zeros((n,0),dtype=object)
    assert F.shape[0]==n
    return F@F.T
def num(f,k,n):
    a=f[k].astype(object);assert a.shape==n and a.min()>=0
    return a
def common(f,pointed):
    P=perm(6 if pointed else 7)
    base=5 if pointed else 7
    n=P.shape[1]
    if pointed:P=np.tile(P,(n,1))
    t=len(P);ii=np.arange(t)
    z=np.repeat(np.arange(n),factorial(n)) if pointed else None
    rest=np.broadcast_to(np.arange(n),(t,n))
    if pointed:rest=rest[rest!=z[:,None]].reshape(t,n-1)
    def col(ids):return P[ii[:,None],ids]
    g=np.zeros(t,dtype=object)
    L=f['link'].astype(object);assert L.shape==(120,) and np.array_equal(L,L[rank(4-np.argsort(perm(5),axis=1))])
    if pointed:
        g+=L[rank(col(rest))]*T*E*420
    else:
        w=num(f,'global',(194,))
        for a in combinations(range(7),5):g-=L[rank(P[:,a])]*T*E*20
        for a in combinations(range(7),4):
            val=(rank(P[:,a])==10).astype(object)*E
            g+=12*T*(w[192]*(val-lo)+w[193]*(hi-val))
    def getflag(r,s,k,lookup):
        slots=np.sort(np.hstack([r,rest[:,s]]),axis=1)
        bits=(slots[:,:,None]==r[:,None,:]).any(axis=2)@(1<<np.arange(slots.shape[1]))
        v=rank(col(slots))
        return lookup[bits,v],v
    for k in (1,3)if pointed else (1,3,5):
        h=k+int(pointed);m=(n+h)//2
        b=factorial(h);dim=factorial(m)*comb(m,h)//b
        sub=perm(m)
        lookup=np.full((2**m,factorial(m)),-1,dtype=int)
        for j,a in enumerate(combinations(range(m),h)):
            typ=rank(sub[:,a])
            for c in range(b):
                hit=np.where(typ==c)[0]
                lookup[sum(1<<r for r in a),hit]=j*len(hit)+np.arange(len(hit))
        nm=lambda i:'R%d_%d'%(k,i) if pointed else 'G%d'%({1:0,3:1,5:7}[k]+i)
        G=np.stack([gram(f,nm(j),dim) for j in range(b*h if pointed else b)])
        size=comb(base,k)*comb(base-k,m-h)
        assert 420%size==0
        for a in combinations(range(base),k):
            roots=rest[:,a]
            if pointed:roots=np.sort(np.column_stack([roots,z]),axis=1)
            C=rank(col(roots))
            if pointed:C+=b*(roots<z[:,None]).sum(1)
            left=set(range(base))-set(a)
            for s in combinations(sorted(left),m-h):
                i,u=getflag(roots,s,h,lookup)
                j,v=getflag(roots,tuple(left-set(s)),h,lookup)
                assert i.min()>=0 and j.min()>=0
                g+=(420//size)*E*G[C,i,j]
                if not pointed and k==1:
                    hit=(v==10).astype(object)*E
                    g+=T*3*(w[i]*(hit-lo)+w[i+96]*(hi-hit))
    if not pointed:return rotmax(g,P)
    return g,P,rest,z
def regions(x,y,s,kind):
    if kind=='center':A=[x-s]
    elif kind=='wedge':A=[s-x,x-y]
    elif kind=='diag0':A=[s-x+y,s+x-y]
    elif kind=='corner':A=[s-x,s-y]
    elif kind=='lower':A=[28-x,x-18,y-x,72-y]
    elif kind=='upper':A=[28-x,x-18,y-72,y+x-100]
    else:raise ValueError(kind)
    return np.stack(A)
def loc(f,bands,flag):
    out=np.zeros(flag([0]).shape,dtype=object)
    for k in [1,2]:
        for factors in ([(0,1),(2,3),(0,2),(1,3),(0,3),(1,2)]if k==1 else [(i,) for i in range(4)]):
            G=gram(f,'Z'+''.join(map(str,factors)),4 if k==1 else 18)
            samples=0;total=out*0
            for a in combinations(range(5),k):
                for b in combinations(sorted(set(range(5))-set(a)),k):
                    rem=sorted(set(range(5))-set(a)-set(b))
                    for t in permutations(rem,len(factors)):
                        v=np.prod([bands[c,:,u]for c,u in zip(factors,t)],axis=0)
                        total+=G[flag(a),flag(b)]*v;samples+=1
            unit,d=divmod(420*E,samples*100**len(factors));assert d==0
            out+=unit*total
    q=f['products'].astype(object);assert q.min()>=0
    for j in (2,3,4):
        n=(6-j)*factorial(6-j)
        for fac in combinations_with_replacement(range(4),j):
            if len(set(fac))==1:continue
            w=q[:n];q=q[n:]
            total=out*0;samples=0
            for t in permutations(range(5),j):
                v=np.prod([bands[c,:,u]for c,u in zip(fac,t)],axis=0)
                total+=w[flag(tuple(sorted(set(range(5))-set(t))))]*v;samples+=1
            unit,d=divmod(420*E,samples*100**j);assert d==0
            out+=unit*T*total
    assert not len(q)
    return out
def marked(f,kind,s):
    g,P,rest,z=common(f,True)
    t=len(P);ii=np.arange(t)
    X=np.column_stack([z,rest]);Y=P[ii[:,None],X]
    flagcache={}
    def flag(a):
        a=tuple(a)
        if a not in flagcache:
            ids=np.sort(np.column_stack([z,rest[:,a]]),axis=1)
            flagcache[a]=factorial(len(a)+1)*(ids<z[:,None]).sum(1)+rank(P[ii[:,None],ids])
        return flagcache[a]
    x=100*(rest<z[:,None]);y=100*(Y[:,1:]<Y[:,0,None])
    bands=regions(x,y,s,kind)
    br='bad' in f
    if br:
        assert kind=='lower' and abs(s)==44
        cut=num(f,'cut',(600,));bad=num(f,'bad',(96,))
    w=num(f,'bounds',(len(bands),600))
    for i in range(5):
        a=flag(tuple(j for j in range(5)if i!=j))
        if br:g+=84*(E//100)*T*cut[a]*(s-y[:,i]if s>0 else s+y[:,i])
        g+=(84*E//100)*T*(w[:,a]*bands[:,:,i]).sum(axis=0)
    v=num(f,'roles',(10,36))
    for i,j in permutations(range(1,6),2):
        a=(0,i,j)
        b=rank(X[:,a])*6+rank(Y[:,a])
        others=[k for k in range(1,6)if k not in a]
        def hit(h,u):
            # Order by x with a replacement y and compute rank from scratch.
            xx=np.column_stack([X[:,others],X[:,a[h]]])
            yy=np.column_stack([Y[:,others],Y[:,a[u]]])
            return (rank(np.take_along_axis(yy,np.argsort(xx,axis=1),axis=1))==10).astype(object)*E
        r=hit(0,0);m=hit(1,1)
        g+=21*T*sum(v[h,b]*val for h,val in enumerate([r-lo,hi-r,m-lo,hi-m]+[hi-hit(c,d) for c,d in permutations(range(3),2)]))
        if kind in ('upper','lower'):
            right=(X[:,i]>z)&(X[:,j]>X[:,i])&(Y[:,i]<Y[:,0])&(Y[:,j]>Y[:,0])
            multi=(X[:,i]<z)&(X[:,j]>z)&(Y[:,i]>Y[:,0])&(Y[:,j]>Y[:,0])
            if br:
                tag=flag([k-1 for k in others])
                g+=21*T*bad[tag]*(17300000+E*(multi.astype(object)-right.astype(object)))
            else:g+=21*E*T*T*(right.astype(object) if kind=='upper'else multi.astype(object)-right.astype(object))
    if 'products' in f:g+=loc(f,bands,flag)
    return rotmax(g,P,z) if kind=='center'else max(g)*4
def verify(file,kind,s):
    f=np.load(file,allow_pickle=False)
    assert all(f[k].dtype==np.int64 for k in f.files)
    num=Fraction(s)*100 if 'bad'in f or kind not in ('lower','upper')else 0
    assert int(num)==num
    a=common(f,False);b=marked(f,kind,int(num))
    m=Fraction(a+b,1680*T*T*E)
    print('ordered cross-check',kind,'global',a,'marked',b,'total',m,float(m))
    assert m<(Fraction(s)*(-1 if kind=='lower'else 1) if kind in ('lower','upper') and 'bad' not in f else 0)
if __name__=='__main__':verify(*sys.argv[1:])
