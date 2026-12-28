"""Generate masks for all graphs up to isomorphism and all vertex deletions."""
import numpy as np
from numba import njit,prange, get_num_threads,set_num_threads
from pathlib import Path


@njit(cache=False)
def pop(u):
    n=0
    while u:
        u&=u-1
        n+=1
    return n
@njit(cache=False)
def canonical(rows,n,require_last=True):
    deg=np.empty(10,np.int64)
    order=np.arange(n)
    colors=np.empty(10,np.int64)
    for i in range(n): deg[i]=pop(rows[i])
    for i in range(n):
        # Sort first by degree and then by sorted neighbour degrees
        # More small-degree neighbours precede fewer at equal degree.
        c=deg[i]<<40
        for j in range(n):
            if (rows[i]>>j)&1:c-=1<<(4*(9-deg[j]))
        colors[i]=c
        q=i
        while q and colors[order[q-1]]>c:
            order[q]=order[q-1];q-=1
        order[q]=i
    if require_last and n==10 and colors[9]<colors[order[-1]]:return -1
    best=1<<46
    while True:
        h=0
        for j in range(n-1,0,-1):
            a=rows[order[j]]
            for i in range(j-1,-1,-1):
                h=(h<<1)+((a>>order[i])&1)
        if h<best:best=h
        end=n
        while end>0:
            start=end-1
            while start and colors[order[start-1]]==colors[order[end-1]]:start-=1
            i=end-2
            while i>=start and order[i]>order[i+1]:i-=1
            if i>=start:
                j=end-1
                while order[j]<order[i]:j-=1
                order[j],order[i]=order[i],order[j]
            l=max(i+1,start);r=end-1
            while l<r:
                order[l],order[r]=order[r],order[l];l+=1;r-=1
            if i>=start:break
            end=start
        if end==0:return best

@njit(cache=False)
def rows_of(g,n):
    a=np.zeros(10,np.int64)
    for j in range(n):
        for i in range(j):
            if (g>>(j*(j-1)//2+i))&1:
                a[i]|=1<<j;a[j]|=1<<i
    return a
@njit(cache=False,parallel=True)
def extend(prev,n):
    cand=np.full((len(prev),1<<n),-1,np.int64)
    for q in prange(len(prev)):
        a=rows_of(prev[q],n)
        d=-1;mask=0
        for i in range(n):
            k=pop(a[i])
            if k>d:d=k;mask=0
            if k==d:mask|=1<<i
        b=a.copy()
        for u in range(1<<n):
            if pop(u)+pop(prev[q])>22 or pop(u)<d+int((u&mask)!=0):continue
            for i in range(n):b[i]=a[i]|(((u>>i)&1)<<n)
            b[n]=u
            cand[q,u]=canonical(b,n+1)
    return cand


from time import perf_counter
from pathlib import Path
here=Path(__file__).resolve().parent

import nine

set_num_threads(min(12,get_num_threads()))
@njit(cache=False)
def automass(rows,n,g):
    deg=np.empty(10,np.int64)
    order=np.arange(n)
    colors=np.empty(10,np.int64)
    for i in range(n): deg[i]=pop(rows[i])
    for i in range(n):
        # Sort first by degree and then by sorted neighbour degrees
        # More small-degree neighbours precede fewer at equal degree.
        c=deg[i]<<40
        for j in range(n):
            if (rows[i]>>j)&1:c-=1<<(4*(9-deg[j]))
        colors[i]=c
        q=i
        while q and colors[order[q-1]]>c:
            order[q]=order[q-1];q-=1
        order[q]=i
    best=0
    while True:
        h=0
        for j in range(n-1,0,-1):
            a=rows[order[j]]
            for i in range(j-1,-1,-1):
                h=(h<<1)+((a>>order[i])&1)
        if h==g:best+=1
        end=n
        while end>0:
            start=end-1
            while start and colors[order[start-1]]==colors[order[end-1]]:start-=1
            i=end-2
            while i>=start and order[i]>order[i+1]:i-=1
            if i>=start:
                j=end-1
                while order[j]<order[i]:j-=1
                order[j],order[i]=order[i],order[j]
            l=max(i+1,start);r=end-1
            while l<r:
                order[l],order[r]=order[r],order[l];l+=1;r-=1
            if i>=start:break
            end=start
        if end==0:return best


@njit(cache=False,parallel=True)
def delete(G,H,tr):
    out=np.empty((len(G),10),np.int32)
    mass=np.empty(len(G),np.int32)
    for q in prange(len(G)):
        a=rows_of(G[q],10)
        aut=automass(a,10,G[q])
        mass[q]=7257600//max(aut,1) if aut and 3628800%aut==0 else -1
        b=a.copy()
        for j in range(10):
            for u in range(9):
                v=a[u+int(u>=j)]
                b[u]=(v&((1<<j)-1))|((v>>(j+1))<<j)
            r=canonical(b,9)
            z=np.searchsorted(H,r)
            out[q,j]=tr[z] if z<len(H) and H[z]==r else -1
    return out,mass


from itertools import combinations,permutations
set_num_threads(min(12,get_num_threads()))
def bit(i,j):return max(i,j)*(max(i,j)-1)//2+min(i,j)
def base8():
    F=np.array([0],np.int64)
    for n in range(1,8):
        T=nine.extend(F,n)
        F=np.unique(T[T>=0])
    assert len(F)==12346
    u=(1<<28)-1
    B=np.array([canonical(rows_of(int(g)^u,8),8)for g in F])
    idx=np.searchsorted(F,B)
    assert np.array_equal(F[idx],B) and np.array_equal(idx[idx],np.arange(len(F)))
    keep=np.where(idx>=np.arange(len(F)))[0]
    print('root',len(keep),np.sum(idx[keep]==keep),flush=True)
    return F[keep].astype(np.int64),idx[keep]==keep
def maps():
    p=np.array(list(permutations(range(8))))
    b=np.array([bit(p0[x],p0[y])for p0 in p[:1]for y in range(8)for x in range(y)])
    ids=np.array([[bit(a[x],a[y])for y in range(8)for x in range(y)]for a in p],np.int32)
    inv=np.argsort(p,axis=1)
    words=sum((((np.arange(256)[None,:]>>p[:,i,None])&1)<<i).astype(np.uint8)for i in range(8))
    return ids,words
@njit(cache=False,parallel=True)
def tabular(ids):
    Y=np.zeros((4,128,len(ids)),np.int32)
    for j in prange(len(ids)):
        for k in range(4):
            for i in range(1,128):
                a=i&-i
                Y[k,i,j]=Y[k,i-a,j]+(1<<ids[j,7*k+pop(a-1)])
    return Y
@njit(cache=False)
def table(A,G):
    lut=np.full(1<<27,-1,np.int32)
    au=np.zeros((len(G),len(A[0,0])),np.int8)
    used=np.zeros(len(G),np.int32)
    maxm=(1<<28)-1
    for i in range(len(G)):
        h=G[i];n=0
        a=A[0,h&127];b=A[1,(h>>7)&127];c=A[2,(h>>14)&127];d=A[3,h>>21]
        for j in range(len(a)):
            g=a[j]+b[j]+c[j]+d[j]
            if g==h:au[i,j]=1;n+=1
            elif g==maxm-h:au[i,j]=-1;n+=1
            flip=g>>27
            if flip:g=maxm-g
            entry=(i<<17)+(flip<<16)+j
            if lut[g]<0:lut[g]=entry
            else:assert lut[g]>>17==i
        used[i]=n
    return lut,au,used
def indexes():
    # Fixed 9-bit pieces of a 45-bit mask to an 8-vertex subgraph, two words and the missing edge
    perm=[]
    for a,b in combinations(range(10),2):
        p=[z for z in range(10)if z!=a and z!=b]+[a,b]
        entry=[bit(p[i],p[j]) for j in range(10)for i in range(j)]
        perm.append(np.argsort(entry))
    code=np.arange(512,dtype=np.int64)
    return np.ascontiguousarray(sum(((code>>i)&1)[None,None,:]<<np.array(perm).reshape(45,5,9)[:,:,i,None]for i in range(9)))
@njit(cache=False)
def insert(g,tab,words,idx,Z):
    big=(1<<27)-1
    for i in prange(len(g)):
        h=g[i]
        a=h&511;b=(h>>9)&511;c=(h>>18)&511;d=(h>>27)&511;e=h>>36
        for j in range(45):
            y=idx[j,0,a]+idx[j,1,b]+idx[j,2,c]+idx[j,3,d]+idx[j,4,e]
            flip=(y>>27)&1
            t=tab[(y&big)^(flip*big)]
            flip=flip^((t>>16)&1)
            v=t&65535
            r=t>>17
            l=int(words[v, (y>>28)&255])^(255*flip)
            k=int(words[v, (y>>36)&255])^(255*flip)
            q=((y>>44)&1)^flip
            u=2*(max(k,l)*(max(k,l)+1)//2+min(k,l))+q
            assert Z[r,u]==-1 or Z[r,u]==i
            Z[r,u]=i
@njit(cache=False,parallel=True)
def complete(Z,words,a,idx,counts):
    out=np.zeros(len(Z),np.int32)
    for k in prange(len(Z)):
        for y in range(256):
            for x in range(y+1):
                for e in range(2):
                    v=y*(y+1)+2*x+e
                    if Z[k,v]<0:continue
                    w=Z[k,v]
                    for q in range(counts[k],counts[k+1]):
                        t=idx[q]
                        b=(a[q]<0)
                        m=int(words[t,x])^(255*b);n=int(words[t,y])^(255*b)
                        r=max(m,n)*(max(m,n)+1)+2*min(m,n)+(e^b)
                        if Z[k,r]>=0 and Z[k,r]!=w:out[k]+=1
                        Z[k,r]=w
    return out
@njit(cache=False)
def add_mass(z,wt,count):
    for i in range(len(z)):
        for a in range(256):
            for b in range(a+1):
                j=a*(a+1)+2*b
                w=wt[i]*(1+int(a!=b))
                count[z[i,j]]+=w
                count[z[i,j+1]]+=w
def build8(g,mass):
    start=perf_counter()
    def log(*a):print(round(perf_counter()-start,3),*a,flush=True)
    G,selfc=base8()
    ids,words=maps()
    A=tabular(ids)
    log('maps',A.shape)
    tab,au,n=table(A,G)
    log('lookup',tab.min(),tab.max(),n.sum())
    assert tab.min()>=0
    r,j=np.nonzero(au)
    es=au[r,j].copy();counts=np.cumsum(np.r_[0,n])
    del A,au
    assert n.min()>0 and ((2*40320)%n==0).all()
    wt=(2*40320)//n
    assert wt.sum()==1<<28

    idx=indexes()
    Z=np.full((len(G),256*257),-1,np.int32)
    insert(g,tab,words,idx,Z)
    log('populated',np.sum(Z>=0),Z.shape)
    B=complete(Z,words,es,j,counts)
    log('expanded',Z.min(),Z.max(),B.sum())
    assert Z.min()>=0 and B.sum()==0

    count=np.zeros(len(mass),np.int64)
    add_mass(Z,wt.astype(np.int64),count)
    log('mass',count.sum(),abs(count-mass).max(),(count!=mass).sum())
    assert np.array_equal(count,mass)
    return Z,wt,tab,words


def ranks(G):
    c=np.array([canonical(rows_of(((1<<36)-1)^g,9),9)for g in G])
    comp=np.searchsorted(G,c)
    a=np.arange(len(G))
    assert np.array_equal(G[comp],c) and np.array_equal(comp[comp],a)
    return comp,(np.cumsum(a<=comp)-1)[np.minimum(a,comp)]

# H is stored in units 2^(-22).  Split products at bit 24.
S=1<<22
W=1<<24
@njit(cache=False)
def pieces(Z,wt,H,hi,lo):
    for i in range(len(Z)):
        for a in range(256):
            for b in range(a+1):
                j=a*(a+1)+2*b
                s=np.int64(0)
                for p in range(H.shape[1]):
                    s+=H[i,p,a]*H[i,p,b]
                w=wt[i]*(1+int(a!=b))
                q=s>>24
                r=s-(q<<24)
                g=Z[i,j];h=Z[i,j+1]
                hi[g]+=w*q;hi[h]+=w*q
                lo[g]+=w*r;lo[h]+=w*r
def gram(X,wt,m,H):
    assert H.dtype==np.int32 and H.shape==(6178,4,256)
    top=max(-int(H.min()),int(H.max()))**2*H.shape[1]
    assert top<2**63 and W==1<<24
    assert max(W,1+(top//W))*max(int(m.max()),2*int(wt.max()))<2**63
    hi=np.zeros(len(m),np.int64)
    lo=np.zeros(len(m),np.int64)
    pieces(X,wt.astype(np.int64),H.astype(np.int64),hi,lo)
    assert int(lo.min())>=0 and int(lo.max())<W*int(m.max())
    return hi,lo
