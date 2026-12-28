"""Check an upper bound with six-vertex stationarity and the extra Hessian inequality."""
from upper import *
from odd import bit,edges,proj,project
from itertools import permutations
import json
import tests
@nb.njit(parallel=True,cache=False)
def ctx(gs,R,E,id0,P):
    X=np.zeros((len(gs),len(R)),np.int32)
    for i in nb.prange(len(gs)):
        for j in range(len(R)):
            X[i,j]=id0[proj(gs[i],R[j])]*2+P[proj(gs[i],E[j])]
    return X
def context(g):
    
    k=6;L=(1<<15)-1
    rw=np.arange(L+1)
    canon=np.minimum.reduce([project(np.minimum(rw,L-rw),(0,)+p) for p in permutations(range(1,k))]+[project(np.maximum(rw,L-rw),(0,)+p) for p in permutations(range(1,k))])
    ids=np.unique(canon,return_inverse=True)[1].ravel()
    P=np.array([int(sorted(sum(x>>bit(i,j)&1 for j in range(4) if j!=i)for i in range(4))==[1,1,2,2])for x in range(64)])
    R=[];E=[]
    for a in range(9):
        for r in combinations([i for i in range(9)if i!=a],k-1):
            e=tuple(i for i in range(9)if i!=a and i not in r)
            R.append(edges((a,)+r));E.append(edges((a,)+e))
    X=ctx(g,np.array(R),np.array(E),ids,P)
    return X
def bounded(gs):
    den=lcm(126,*steps.values())
    x=counts(gs).astype(object)*(den//126)*B
    for t in [1,3,5,7]:
        meta=mapping(t)
        A=load(t,meta)
        vals=[int(check_psd(H,t))for H in A]
        log('Positive definite',t,len(vals),'margin',min(vals))
        y=apply(gs,t,A,meta)
        x+=y.astype(object)*(den//steps[t])
        del A,meta
    c=np.searchsorted(gs,reverse(gs))
    assert np.array_equal(c[c],np.arange(len(gs)))
    return x+x[c],2*den*B
def weighted(groups,s):
    out=np.empty(len(groups),object)
    for j in range(0,len(groups),2000):
        a=groups[j:j+2000]
        out[j:j+2000]=s[a].sum(1)
    return out
def nine_scores(gs,comp):
    den0,n,d,co,factor=json.loads((dir0/'lin.json').read_text())
    assert type(den0)==type(n)==type(d)==int
    assert all(type(x)==int for x in co) and len(co)==273
    assert 0<n<d and den0>0 and co[-1]<=0
    L=Fraction(n,d)
    alpha=min(co[:-1])
    lo=1+Fraction(alpha+3*co[-1],den0)
    assert lo>0
    A,q=bounded(gs)
    h=context(gs)
    assert h.min()==0 and h.max()==543 and h.shape[1]==504
    cw=np.array([v*(d*k-n)for v in co[:-1] for k in range(2)],dtype=object)
    a=weighted(h,cw)
    del h
    b=np.zeros(len(gs),dtype=object)
    z=22680*6000**2
    if co[-1]:
        M=tests.table_cnd(gs,*tests.cut())
        b=co[-1]*(M[:,0].astype(object)*d**3-z*n**3)
    D=lcm(q,504*d*den0,z*d**3*den0,d)
    r=A*(D//q)+a*(D//(504*d*den0))+b*(D//(z*d**3*den0))-n*(D//d)
    assert np.array_equal(r,r[comp])
    keep=np.flatnonzero(np.arange(len(gs))<=comp)
    tau=Fraction(factor)
    hi=1+Fraction(max(co[:-1]),den0)
    assert 0<lo<=hi and tau>0 and len(keep)==137352
    print('reference, two multipliers, ten scale',L,lo,hi,tau,flush=True)
    return r[keep],D,L,lo,hi,tau
