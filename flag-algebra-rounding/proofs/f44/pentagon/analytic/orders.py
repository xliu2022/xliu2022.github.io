"""Recompute all rooted LP and flag rows by literal ordering, including a disjoint witness."""
from pathlib import Path
from itertools import permutations,combinations
from math import comb
import numpy as np
import scipy.sparse as sp
from products import compute,compute_map,meta
def audit(data,flags):
    M=5096
    # Build the bit matrix independently of the subset routines.
    idx=np.arange(M)
    g=np.zeros((M,7,7),dtype='i8')
    for b,(j,i) in enumerate((j,i)for j in range(7)for i in range(j)):
        g[:,i,j]=g[:,j,i]=(data['code']>>b)&1
    def bits(p):
        c=np.zeros(M,dtype='i8')
        for j in range(len(p)-1,-1,-1):
            for i in range(j-1,-1,-1):
                c=c*2+g[:,p[j],p[i]]
        return c
    def has(n):
        # Complement of 0,1,2,3,4 path; position 5 is isolated if present.
        out=np.zeros(1<<comb(n,2),dtype='i8')
        for p in permutations(range(n)):
            m=0
            for i,j in combinations(range(5),2):
                if abs(i-j)!=1:
                    a,b=sorted((p[i],p[j]));m|=1<<(comb(b,2)+a)
            out[m]=1
        return out
    def canonical(n,k):
        x=np.arange(1<<comb(n,2),dtype='i8')
        key=x
        for p in permutations(range(k,n)):
            z=tuple(range(k))+p
            y=x*0
            for j in range(n-1,-1,-1):
                for i in range(j-1,-1,-1):
                    a,b=sorted((z[i],z[j]));y=y*2+((x>>(comb(b,2)+a))&1)
            key=np.minimum(key,y)
        return key,np.unique(key,return_inverse=True)[1]
    hh=has(5);ff=has(6)
    _,key=canonical(6,1)
    L={k:np.zeros_like(v) for k,v in data.items() if k!='code'}
    # Rerank flag indices. The extractor uses the raw code on extensions.
    f={};offset=0
    for t in [1,3,5]:
        spec=[b for b in meta.local() if b['t']==t]
        m=(7+t)//2
        tab=np.asarray(spec[0]['flag']); nf=spec[0]['n']
        K,_=canonical(t,1)
        K2,Q=canonical(m,t)
        I=Q[np.arange(len(tab))<<comb(t,2)]
        assert len(np.unique(I))==nf
        assert (np.unique(tab,return_index=True)[1].size==nf)
        reorder=np.full(max(I)+1,-1)
        reorder[I]=tab
        assert np.array_equal(reorder[I],tab)
        base=np.full(len(K),-1)
        for b in spec:
            assert K[b['root']]==b['root'] and np.array_equal(tab,b['flag'])
            base[b['root']]=offset
            offset+=nf*nf
        aut=np.bincount(K)[K]
        mult=aut # orbit sizes
        f[t]=(base,nf,tab,mult)
    assert offset==flags.shape[1]
    Mindex=[]
    for p in permutations(range(6)):
        y=p[0];root=6
        yy=g[:,y,root]
        six=bits(p);five=bits(p[:5])
        L['f'][idx,yy]+=ff[six]
        L['h'][idx,yy]+=hh[five]
        L['rF'][idx,yy]+=ff[bits((root,)+p[1:])]
        L['rH'][idx,yy]+=hh[bits((root,)+p[1:5])]
        L['freq'][idx,yy]+=1
        ks=key[bits((root,)+p[1:])]
        L['M0'][idx,ks]+=1;L['M1'][idx,ks]+=yy
        # p[-1] is the witness. It occurs in neither completion.
        cond=bits((root,y,p[-1]))
        m5=bits((root,)+p[:4]);m6=bits((root,)+p[:5])
        L['PF'][idx,cond]+=ff[m6]-ff[m6^1]
        L['PH'][idx,cond]+=hh[m5]-hh[m5^1]
        for t in f:
            a=(7-t)//2;u=(root,)+p[:t-1]
            B,nf,T,o=f[t];r=bits(u)
            ll=T[bits(u+p[t-1:t-1+a])>>comb(t,2)]
            rr=T[bits(u+p[t-1+a:])>>comb(t,2)]
            ok=B[r]>=0
            Mindex.append(np.array((idx[ok],B[r[ok]]+nf*ll[ok]+rr[ok],o[r[ok]]),dtype='i4'))
    W=np.concatenate(Mindex,axis=1)
    assert W.max()<2**31
    A=sp.csr_matrix((W[2],(W[0],W[1])),shape=flags.shape)
    assert (A-flags).nnz==0
    for name,k in zip(('h','f','rH','rF','M0','M1','freq','PH','PF'),(24,120,24,120,120,120,120,6,6)):
        assert np.array_equal(L[name],k*data[name]),name
    print('Every coefficient agrees on',M*720,'orderings. PASS.')
if __name__=='__main__':
    c=compute();audit(c,compute_map(c))
