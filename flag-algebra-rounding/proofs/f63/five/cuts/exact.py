"""Exact verification of rooted-degree exclusions for X."""
from products import *
from math import lcm
def blocks():
    n=0; B=[]
    for t in (1,3,5):
        z=[b for b in meta.local() if b['t']==t];q=z[0]['n']
        i=n+q*q*len(z)
        B.append((n,i,q))
        n=i
    return B,n
scale=1<<24
def check(c,M,path,lo,hi,l,r):
    B,n=blocks()
    src=np.load(path,allow_pickle=False)
    coeff=src['coeff']
    V=src['V']
    assert coeff.dtype=='i8' and V.dtype=='i4' and min(coeff)>=0 and len(V)==n
    R=list(rows(c,lo,hi,l,r))
    assert coeff.shape==(len(R)-1,) and M.shape==(5096,n)
    # Use a common integer denominator. All products below are Python integers.
    mats=np.empty(n,object)
    for a,b,q in B:
        U=V[a:b].reshape(-1,q,q).astype(object)
        mats[a:b]=(U@U.transpose(0,2,1)).ravel()
    den=720
    for name,x,y,z,v in R:
        den=lcm(den,y.denominator)
        if isinstance(v,np.ndarray):
            den=lcm(den,*[a.denominator for a in v])
        else:den=lcm(den,v.denominator)
    den*=30
    out=np.add.reduceat(mats[M.indices]*M.data.astype(object),M.indptr[:-1])*(den//720)
    for j,(name,x,y,z,v) in enumerate(R):
        # The first inequality has fixed coefficient 1/30.
        mul=int(coeff[j-1]) if j else scale**2
        if mul==0: continue
        if isinstance(v,np.ndarray): iv=np.array([int(den*a)for a in v],object)
        else:iv=int(den*v)
        if name.startswith(('lo','hi')):
            ix=np.flatnonzero(z)
            assert iv==0 and np.count_nonzero(x[ix])==np.count_nonzero(x)
            out[ix]+=mul*(x[ix].astype(object)*den+int(den*y)*z[ix].astype(object))
            continue
        term=x.astype(object)*den+int(den*y)*np.asarray(z,object)+iv
        if j==0:
            assert np.all(term%30==0)
            term//=30
        out+=term*mul
    assert all(isinstance(a,int) for a in out)
    mx=max(out)
    mr=Q(mx,den*scale**2)
    print('degree interval',str(lo),str(hi),'lambda',str(l),str(r),'worst host',int(np.argmax(out)),'max',mr,float(mr),flush=True)
    assert mx<0
    return mr
