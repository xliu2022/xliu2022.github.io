"""All 40320 hosts, exact integers. Gram multiplications on Python integers."""
from u7 import verify
from independent import rank
import sys,math
import numpy as np
from fractions import Fraction as F
from itertools import permutations,combinations
from pathlib import Path
def verify8(path,threshold=None):
    if not __debug__:raise RuntimeError('use Python without -O')
    a=np.load(path,allow_pickle=False)
    assert all(a[key].dtype==np.int64 for key in a.files)
    T=1<<38
    v7,scale=verify(path)
    P=np.asarray(list(permutations(range(8))))
    rr=rank(7-np.argsort(P,axis=1))
    assert np.all(rr[rr[rr[rr]]]==np.arange(len(P)))
    def rot(s):return s+s[rr]+s[rr[rr]]+s[rr[rr[rr]]]
    def sub(n):return {t:rank(P[:,t]) for t in combinations(range(8),n)}
    f7=sub(7)
    C7,D7=np.array([v7[t] for t in permutations(range(7))],dtype=object).T
    C=sum(C7[w]for w in f7.values())
    D=sum(D7[w]for w in f7.values())
    assert scale*8==13440*T*T
    # 280 rooted products per host, before rotational averaging
    w=a['eight'].astype(object)
    assert w.shape==(600,)
    C8=np.zeros(len(P),dtype=object)
    D8=C8.copy()
    sub4,sub5=sub(4),sub(5)
    for S,b in sub5.items():
        for j,t in enumerate(S):
            other=tuple(i for i in range(8) if i==t or i not in S)
            dd=w[120*j+b]
            D8+=dd
            C8+=dd*(sub4[other]==10)
    C8*=12*T;D8*=12*T
    for k in (0,2,4,6):
        m=4+k//2
        host={4:sub4,5:sub5,7:f7}.get(m)
        if host is None:host=sub(m)
        perm=np.array(list(permutations(range(m))))
        nn=math.factorial(k);each=math.factorial(m)//nn
        width=math.comb(m,k)*each
        table={}
        for j,s in enumerate(combinations(range(m),k)):
            types=rank(perm[:,s])
            ordered=np.argsort(types,kind='stable')
            lab=np.empty(len(types),dtype=int)
            lab[ordered]=np.tile(np.arange(each),nn)+j*each
            table[s]=lab
        # Index a subset of the flags for each root type, missing entries mean 0.
        pos=np.full((nn,width),-1,int)
        entries=[];offset=np.zeros(nn,int);size=np.zeros(nn,int)
        for b in range(nn):
            name='%d_%d'%(k,b)
            if 'I'+name not in a:continue
            ix=a['I'+name];mat=a['A'+name].astype(object)
            assert ix.ndim==1 and mat.ndim==2 and len(ix)==len(mat)
            assert min(ix)>=0 and max(ix)<width and len(set(ix))==len(ix)
            pos[b,ix]=np.arange(len(ix));offset[b]=len(entries);size[b]=len(ix)
            entries.extend((mat@mat.T).ravel())
        entries=np.asarray(entries,dtype=object)
        n=0;S=np.zeros(len(P),dtype=object)
        for r in combinations(range(8),k):
            tpe=rank(P[:,r])
            tv=[i for i in range(8) if i not in r]
            def code(ex):
                h=tuple(sorted(r+ex))
                lab=table[tuple(h.index(i)for i in r)][host[h]]
                return pos[tpe,lab]
            for rest in combinations(tv[1:],m-k):
                i,j=code(rest),code(tuple(t for t in tv if t not in rest))
                ix=np.flatnonzero((i>=0)&(j>=0))
                bb=tpe[ix]
                S[ix]+=entries[offset[bb]+i[ix]*size[bb]+j[ix]]
                n+=1
        assert n==[35,280,210,28][k//2] and 3360%n==0
        C8+=S*(3360//n)
        print('checked root size',k,'splits',n,flush=True)
    C+=rot(C8);D+=rot(D8)
    assert all(C[rr]==C) and all(D[rr]==D)
    val=max((F(x,y),j) for j,(x,y) in enumerate(zip(C,D)) if y>0)
    print('bound',val,float(val[0]),'min slope',min(D))
    print('slope nonpositive',sum(v<=0 for v in D))
    old=F(294663031210307331897681,2812495448728776841625600)
    print('old endpoint margin',min(D*old.numerator-C*old.denominator))
    if threshold:
        assert val[0]<F(threshold) and all(x*old.denominator<y*old.numerator for x,y in zip(C,D))
        print('PASS',threshold)
    return C,D,scale*8
if __name__=='__main__':verify8(*sys.argv[1:])
