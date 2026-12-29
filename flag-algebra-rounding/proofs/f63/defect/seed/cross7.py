"""Independent subset enumeration of the seven-point tables used by audit7.py."""
from itertools import combinations, permutations
from math import factorial, comb
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
from four import bit,sub,hosts
if not __debug__: raise RuntimeError('assertions required')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import audit7 as a
def representatives(k,t=0):
    # Full canonical masks with the first t vertices labelled. For flags, the
    # internal root mask is omitted. This shifts out a common low-order suffix.
    b=comb(t,2)
    v=np.arange(1<<(comb(k,2)-b),dtype='int64')<<b
    best=v.copy()
    for r in permutations(range(t,k)):
        best=np.minimum(best,sub(v,tuple(range(t))+r))
    return np.unique(best,return_inverse=True)
def check():
    H=np.loadtxt(a.base/'hosts.txt',dtype='int64')
    Y=a.ordered(H)
    D=a.indicators(Y);D.update(a.extra(Y))
    T6,T5=a.tags(Y)
    G6,J6=hosts()
    assert len(G6)==156 and G6[120]==3873
    G5,J5=representatives(5)
    assert len(G5)==34 and {15,255}<=set(G5)
    K,idx=representatives(6,1)
    assert len(K)==544
    V=range(7)
    col=np.arange(1044)
    m=np.zeros_like(D['M0']);h=m.copy()
    v=np.zeros_like(T6);w=np.zeros_like(T5)
    fp=np.zeros_like(H);fe=fp.copy()
    for omitted in V:
        X=[j for j in V if j!=omitted]
        tag=J6[sub(H,X)]
        v[col,tag]+=720
        good=G6[tag]==1461
        fp+=720*good
        for root in X:
            z=idx[sub(H,[root]+[j for j in X if j!=root])]
            e=(H&bit(omitted,root))!=0
            m[col,z]+=120;h[col,z]+=120*e
            fe+=120*(e&good)
    for x in combinations(V,5):
        w[col,J5[sub(H,x)]]+=240
    assert np.array_equal(v,T6) and np.array_equal(w,T5)
    assert np.array_equal(m,D['M0']) and np.array_equal(h,D['M1'])
    assert np.array_equal(fp,D['f']) and np.array_equal(fe,D['a']) and np.array_equal(fp-fe,D['aa'])
    edges=sum((H&bit(x,y))!=0 for x,y in combinations(V,2))*240
    triples=np.array([sum((H&bit(i,j))!=0 for i,j in combinations(x,2)) for x in combinations(V,3)])
    assert np.array_equal(edges,D['d']) and np.array_equal(edges,(Y&1).sum(0))
    assert np.array_equal((triples==2).sum(0)*144,3*((Y&7)==3).sum(0))
    assert np.array_equal((triples==3).sum(0)*144,((Y&7)==7).sum(0))
    print('1044 hosts: all 156+34 columns, six-point roles, degrees, three-point events PASS',flush=True)
    blocks=dict(a.products(Y))
    used=0
    for t in (1,3,5):
        k=(7-t)//2
        Rt,Ir=representatives(t)
        Rt=list(Rt)
        flag,Ig=representatives(t+k,t)
        n=len(flag)
        # One canonical root orientation per subset, followed by its stabilizer.
        parties={z:[] for z in Rt}
        sizes={}
        for z in Rt:
            sizes[z]=len({sub(int(z),p)for p in permutations(range(t))})
        for S in combinations(V,t):
            other=tuple(j for j in V if j not in S)
            ways=[(p,tuple(j for j in other if j not in p))for p in combinations(other,k)]
            root=sub(H,S)
            for pi in permutations(range(t)):
                M=np.broadcast_to(sub(root,pi),H.shape)
                mask=M==np.asarray(Rt)[Ir[root]]
                if not np.any(mask):continue
                I=np.flatnonzero(mask)
                A=tuple(S[i]for i in pi)
                for left,right in ways:
                    def tag(ext):return Ig[sub(H[I],A+ext)>>comb(t,2)]
                    codes=tag(left)*n+tag(right)
                    for z in np.unique(M[I]):
                        sel=M[I]==z
                        parties[z].append((I[sel],codes[sel]))
        for z in Rt:
            rows,cols=map(np.concatenate,zip(*parties[z]))
            mult=sizes[z]*factorial(k)**2
            B=sp.csr_matrix((np.full(len(rows),mult,dtype='int64'),(rows,cols)),shape=(len(H),n*n))
            assert (B!=blocks[t,z,n]).nnz==0
            used+=1
        print('t',t,'matched',len(Rt),'blocks of size',n,flush=True)
    assert used==len(blocks)==39
if __name__=='__main__':check()
