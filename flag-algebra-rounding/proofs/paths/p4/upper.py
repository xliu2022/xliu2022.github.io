"""Independent verifier of an ordinary ninth-order upper bound for i(P4)."""
from barrier import *
from math import comb
from nine import rows_of,canonical
B=2**46
steps={1:315,3:840,5:378,7:36}

def mapping(t):
    if t==7:
        ids,pp,ac,M,sz,reps=seven.tables(True)
        comp=reps^((1<<21)-1)
        return (ids[comp],ac[pp[comp]][:,::-1],128,M,(ids,pp,ac,M,sz))
    reps,ids,pp,ac,d,auto,co=odd.table(t,True)
    comp=reps^((1<<comb(t,2))-1)
    links=ac[pp[comp]][:,len(ac[0])-1-co]
    return (ids[comp],links,d,auto,(ids,pp,ac))

def orbits(t,j,d,M):
    if t==7:
        return M[j]-M[j,0,0]
    labels=np.arange(d*d,dtype=np.int32).reshape(d,d)
    labels=np.minimum(labels,labels.T)
    Z=labels.copy()
    for p in M[j]:np.minimum(Z,labels[p[:,None],p],out=Z)
    reps=Z.ravel()==np.arange(d*d)
    rank=np.cumsum(reps,dtype=np.int32)-1
    return rank[Z]

def load(t,meta):
    comp,links,d,M,info=meta
    n=len(comp)
    vec=np.fromfile(dir0/f'upper{t}.bin',dtype='<i8')
    mat=np.zeros((n,d,d),np.int64)
    k=0
    assert np.array_equal(comp[comp],np.arange(n))
    for j,h in enumerate(comp):
        if j>h:continue
        C=orbits(t,j,d,M)
        size=int(C.max())+1
        assert C.min()==0
        mat[j]=vec[k:k+size][C];k+=size
        if j<h:
            p=links[j]
            assert sorted(p)==list(range(d))
            mat[h][p[:,None],p]=mat[j]
    assert k==len(vec)
    log('Coefficients',t,k)
    return mat

@nb.njit(parallel=True)
def score(out,A,D):
    for i in nb.prange(len(D)):
        z=np.int64(0)
        for j in D[i]:z+=A[j]
        out[i]=z

@nb.njit(parallel=True)
def reverse(gs):
    ans=np.empty_like(gs)
    for i in nb.prange(len(gs)):
        ans[i]=canonical(rows_of(((1<<36)-1)^gs[i],9),9)
    return ans

def apply(gs,t,A,meta):
    _,_,d,M,info=meta
    assert max(abs(int(A.max())),abs(int(A.min())))*steps[t]<2**63
    out=np.empty(len(gs),np.int64)
    if t==7:
        ids,pp,ac,M,sz=info
        vec=np.zeros(len(sz),np.int64)
        vec[M]=A
        assert np.array_equal(vec[M],A)
        E=[]
        for a,b in combinations(range(9),2):
            p=[v for v in range(9) if v not in (a,b)]
            E.append(odd.edges(p)+[odd.bit(i,j) for i in (a,b) for j in p])
        D=seven.incidence(gs,np.array(E,np.int32),ids,pp,ac,M)
        assert D.min()>=0 and D.max()<len(sz) and D.shape[1]==36
        score(out,vec,D)
        return out
    ids,pp,ac=info
    for H,perms in zip(A,M):
        for p in perms:assert np.array_equal(H,H[p[:,None],p])
    r,e=odd.sets(t);k=steps[t]
    assert len(r)*e.shape[1]==2*k
    for j in range(0,len(gs),6000):
        G=gs[j:j+6000]
        D=np.empty((len(G),k),np.int32)
        odd.put(D,G,r,e,ids,pp,ac,d)
        assert D.min()>=0 and D.max()<A.size<2**31
        score(out[j:j+6000],A.ravel(),D)
    return out
