"""Structural recognition of a pendant path of length two attached at a degree-three vertex of a diamond."""
from common import *
from degrees import sub
import seeds
def target_set():
    T=np.zeros(32768,dtype='i8')
    for g in range(len(T)):
        if g.bit_count()!=7: continue
        N=[{b for b in range(6)if b!=a and g&seeds.bit(a,b)}for a in range(6)]
        d=list(map(len,N))
        if sorted(d)!=[1,2,2,2,3,4]:continue
        u=d.index(4);v=d.index(1);w,=N[v]
        if N[w]=={v,u}:T[g]=1
    assert sum(T)==360
    return T
def audit_roles(opt):
    H=seeds.hosts()
    T=target_set()
    four=np.arange(64,dtype='i4')
    codes=np.minimum.reduce([sub(four,[a,1-a,b,5-b])for a in (0,1)for b in (2,3)])
    _,ab=np.unique(codes,return_inverse=True)
    z=np.zeros_like(opt)
    I=np.arange(len(H))
    for a,b in combinations(range(8),2):
        V=[j for j in range(8)if j not in (a,b)]
        g=sub(H,V)
        for x in V:
            c=2*((H&seeds.bit(a,x)!=0).astype('i4')+(H&seeds.bit(b,x)!=0))+(H&seeds.bit(a,b)!=0)
            z[I,c]+=T[g]
            z[I,c+6]+=1
        for i,j in combinations(range(6),2):
            delta=T[g]-T[g^seeds.bit(i,j)]
            ix=np.flatnonzero(delta)
            pos=ab[sub(H[ix],[V[i],V[j],a,b])]
            z[ix,12+pos]+=delta[ix]
    assert np.array_equal(opt,z)
    print('Direct six-vertex role counts and all pair flips agree.')
