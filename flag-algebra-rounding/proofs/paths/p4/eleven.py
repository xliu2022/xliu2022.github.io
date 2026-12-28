"""A thresholded lift to eleven vertices. All values on ten vertices
are rounded up before evaluating the extension averages."""
import numpy as np
from numba import njit,prange
from fractions import Fraction
from ten import rows_of

SCALE=1<<60
FLOOR=-(1<<55)
LIMIT=120000

@njit(parallel=True,cache=False)
def scan(g,ids,upper,X,tab,words,all_values=False):
    out=np.zeros((len(ids),1024 if all_values else 2),np.int64)
    mask=(1<<27)-1
    for ix in prange(len(ids)):
        z=ids[ix]
        a=rows_of(g[z],10)
        val=np.full(1024,upper[z],np.int64)
        for i in range(10):
            # After deleting i, keep the first eight vertices as roots.
            # The last survivor and the new eleventh point are the two words.
            j=9 if i<9 else 8
            h=0
            l=0
            for v in range(8):
                v0=v+int(v>=i)
                for u in range(v):
                    u0=u+int(u>=i)
                    h|=((a[v0]>>u0)&1)<<(v*(v-1)//2+u)
                l|=((a[j]>>v0)&1)<<v
            flip=h>>27
            t=tab[(h&mask)^(mask*flip)]
            f=flip^((t>>16)&1)
            p=t&65535
            root=t>>17
            b=int(words[p,l])^(255*f)
            for m in range(1024):
                # Drop bit i from m, leaving eight bits and the edge to j.
                rem=(m&((1<<i)-1))|((m>>(i+1))<<i)
                c=int(words[p,rem&255])^(255*f)
                e=(rem>>8)^f
                k=max(b,c)*(max(b,c)+1)+2*min(b,c)+e
                val[m]+=upper[X[root,k]]
        if all_values:
            out[ix,:]=val
            continue
        best=0
        for m in range(1,1024):
            if val[m]>val[best]:best=m
        out[ix,0]=val[best]
        out[ix,1]=best
    return out
def audit(g,upper,mask,m):
    # Independent deletion by bit extraction and canonicalization on ten vertices.
    import ten
    full=mask|(m<<45)
    ans=0
    for skip in range(11):
        p=[i for i in range(11) if i!=skip]
        a=sum(((full>>ten.bit(p[i],p[j]))&1)<<ten.bit(i,j)
              for j in range(10) for i in range(j))
        if a.bit_count()>22:a^=(1<<45)-1
        h=ten.canonical(rows_of(a,10),10,False)
        idx=np.searchsorted(g,h)
        assert int(g[idx])==h
        ans+=int(upper[idx])
    return ans
def lift(g,upper,X,tab,words):
    assert len(g)>LIMIT and upper.dtype==np.int64
    assert int(upper.min())>=FLOOR and int(upper.max())<1<<55
    bound=int(np.partition(upper,-LIMIT-1)[-LIMIT-1])
    ids=np.flatnonzero(upper>bound)
    assert 0<len(ids)<=LIMIT
    a=scan(g,ids,upper,X,tab,words)
    i=int(a[:,0].argmax())
    top=int(a[i,0])
    assert audit(g,upper,int(g[ids[i]]),int(a[i,1]))==top
    q=max(top,11*bound)
    e=Fraction(q,11*SCALE)
    print('11 threshold, seeds, maximum extension sum',bound,len(ids),top,flush=True)
    print('11 witness, new word',int(ids[i]),int(g[ids[i]]),int(a[i,1]),flush=True)
    print('11 residual upper',e,float(e),flush=True)
    K0=8192
    K1=24000
    cut0=max(11*bound,int(np.partition(a[:,0],-K0-1)[-K0-1]) if len(ids)>K0 else 11*bound)
    sub=ids[a[:,0]>cut0]
    assert 0<len(sub)<=K0
    table=scan(g,sub,upper,X,tab,words,True)
    assert int(table.max())==top
    cut1=max(cut0,int(np.partition(table.ravel(),-K1-1)[-K1-1]) if table.size>K1 else cut0)
    rows,cols=np.where(table>cut1)
    assert 0<len(rows)<=K1
    tenids=sub[rows]
    hosts=g[tenids]|(cols.astype(np.int64)<<45)
    prev=table[rows,cols]
    from itertools import combinations
    pairs=list(combinations(range(11),2))
    keep=np.array([[r for r in range(11) if r not in pair] for pair in pairs],np.int32)
    # Restrict each possible word on eleven vertices to each 9-subset.
    rem=sum((((np.arange(2048)[None,:]>>keep[:,i,None])&1)<<i) for i in range(9)).astype(np.int32)
    assert rem.shape==(55,2048)
    k=extend11(hosts,prev,upper,X,tab,words,keep,rem)
    ix=int(k[:,0].argmax())
    high=int(k[ix,0])
    m=int(k[ix,1])
    h=int(hosts[ix])
    assert audit12(g,upper,h,m)==high
    e12=Fraction(max(6*cut1,high),66*SCALE)
    print('12 cut0, retained10, cut1, retained11, top',cut0,len(sub),cut1,len(rows),high,flush=True)
    print('12 host, word',h,m,flush=True)
    print('12 residual upper',e12,float(e12),flush=True)
    assert (bound,len(ids),top)==(868152274,120000,19750326840)
    assert (int(g[ids[i]]),int(a[i,1]))==(31325529340928,967)
    assert (cut0,len(sub),cut1,len(rows),high)==(18248483411,8192,18355867573,23998,116314681859)
    assert (h,m)==(16013285451333632,575)
    return e,e12

@njit(parallel=True,cache=False)
def extend11(hosts,prev,upper,X,tab,words,keep,rem):
    mask=(1<<27)-1
    out=np.zeros((len(hosts),2),np.int64)
    for ix in prange(len(hosts)):
        h=hosts[ix]
        a=np.zeros(11,np.int64)
        for v in range(11):
            for u in range(v):
                if (h>>(v*(v-1)//2+u))&1:
                    a[v]|=1<<u
                    a[u]|=1<<v
        # The 11 ten-subsets omitting the last point are counted in prev.
        val=np.full(2048,prev[ix],np.int64)
        for r in range(55):
            g=0
            l=0
            j=keep[r,8]
            for v in range(8):
                for u in range(v):
                    g|=((a[keep[r,v]]>>keep[r,u])&1)<<(v*(v-1)//2+u)
                l|=((a[j]>>keep[r,v])&1)<<v
            flip=g>>27
            t=tab[(g&mask)^(mask*flip)]
            f=flip^((t>>16)&1)
            p=t&65535
            root=t>>17
            b=int(words[p,l])^(255*f)
            for m in range(2048):
                q=rem[r,m]
                c=int(words[p,q&255])^(255*f)
                e=(q>>8)^f
                k=max(b,c)*(max(b,c)+1)+2*min(b,c)+e
                val[m]+=upper[X[root,k]]
        best=0
        for m in range(1,2048):
            if val[m]>val[best]:best=m
        out[ix,0]=val[best]
        out[ix,1]=best
    return out
def audit12(g,upper,h,m):
    from itertools import combinations
    import ten
    full=h|(m<<55)
    ans=0
    for p in combinations(range(12),10):
        a=sum(((full>>ten.bit(p[i],p[j]))&1)<<ten.bit(i,j)
              for j in range(10) for i in range(j))
        if a.bit_count()>22:a^=(1<<45)-1
        z=ten.canonical(rows_of(a,10),10,False)
        jj=np.searchsorted(g,z)
        assert int(g[jj])==z
        ans+=int(upper[jj])
    return ans
