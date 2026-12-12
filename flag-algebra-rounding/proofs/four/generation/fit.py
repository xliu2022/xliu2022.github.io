"""Fit the reduced semidefinite system by a smooth dual objective."""
import os,sys,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import linalg,sparse,optimize
from model import load,Block,TARGET
from model import initialize,project
def cross(b,sel):
    n=len(b.codes); ca=b.pair[sel].tocoo(); ids=np.unique(np.r_[ca.col//n,ca.col%n]); s=len(ids)
    if not s:return 0
    pair=b.pair[:,(ids[:,None]*n+ids).ravel()].astype(float)/(40320*b.scale)
    P=b.proj[np.ix_(ids,ids)]
    assert np.max(abs((b.proj[ids].T@P).T-b.proj[ids]),initial=0)<1e-9
    ns=len(sel);res=np.empty((6431,ns))
    for j in range(0,ns,120):
        group=sel[j:j+120];v=pair[group].toarray().reshape(-1,s,s);v=(v+v.transpose(0,2,1))*.5
        v=P@v@P
        res[:,j:j+len(group)]=pair@np.ascontiguousarray(v.reshape(len(group),-1).T)
    return res
def solve(delta,slack,limit):
    d,bs=load()
    sel=np.flatnonzero(np.load('lev.npy')<3);other=np.flatnonzero(np.load('lev.npy')>=3)
    d=d['nind']/70-TARGET; tables=[];off=0
    for b in bs:
        a=initialize(b,off);tables.append(a);off+=a.shape[1]
    A=sparse.hstack(tables,format='csr'); AT=A.T.tocsr()
    x0=np.concatenate([b.proj[b.ii,b.jj]*b.norms for b in bs])*delta
    d=d-A@x0;d[other]-=slack
    tick=time.time()
    if not os.path.exists('cross.npy'):
        gram=np.zeros((6431,len(sel)))
        for i,b in enumerate(bs):
            gram+=cross(b,sel)
            if i%20==0:print('cross',i,round(time.time()-tick,1),flush=True)
        np.save('cross.npy',gram)
    else:gram=np.load('cross.npy')
    eig,U=linalg.eigh(gram[sel]); pos=eig>1e-10
    L=U[:,pos]/np.sqrt(eig[pos]);C=gram[other]@L
    print('rank',sum(pos),'spectrum lower',eig[pos][0], 'target membership',max(abs(U[:,~pos].T@d[sel])),flush=True)
    scale=np.sqrt(np.maximum(.00001,A[other].multiply(A[other]).sum(axis=1).A1-(C*C).sum(axis=1)))
    # Keep all inactive inequalities as simple upper bounds in dual coordinates.
    groups=[[] for _ in range(8)];cost=np.zeros(8)
    for b in sorted(bs,key=lambda b:-len(b.codes)):
        k=cost.argmin();groups[k].append(b);cost[k]+=len(b.codes)**2.5
    pool=ThreadPoolExecutor(len(groups));nfev=0
    def evaluate(x,save=False):
        nonlocal nfev
        nfev+=1
        y=np.empty(6431);y[other]=x[L.shape[1]:]/scale
        y[sel]=L@(x[:L.shape[1]]-C.T@y[other])
        v=AT@y;out=np.empty_like(v)
        def group(gr):
            for b in gr:
                sl=slice(b.offset,b.offset+len(b.ii));out[sl]=project(b,v[sl])
        list(pool.map(group,groups))
        aq=A@out;r=aq-d
        obj=.5*(out@out)-d@y
        gs=L.T@r[sel];go=(r[other]-C@gs)/scale
        grad=np.r_[gs,go]
        err=max(np.max(abs(r[sel])),max(r[other]))
        if nfev%50==1 or save:
            print(nfev,round(time.time()-tick,1),'objective',round(obj,9),'error',err,'sharp',max(abs(r[sel])),'grad-sharp',np.linalg.norm(gs),'dualnorm',np.linalg.norm(x),'active',np.count_nonzero(y[other]),flush=True)
        if nfev%250==1 or save:
            np.save('jet-x.npy',x);np.savez('jet-trial.npz',q=out+x0,r=r,delta=delta,slack=slack)
        return obj,grad
    size=L.shape[1]+len(other)
    init=np.load('jet-x.npy') if os.path.exists('jet-x.npy') else np.zeros(size)
    bounds=[(None,None)]*L.shape[1]+[(None,0.)]*len(other)
    res=optimize.minimize(evaluate,init,jac=True,method='L-BFGS-B',bounds=bounds,options=dict(maxiter=limit,ftol=1e-15,gtol=1e-10,maxcor=40,maxls=40))
    print(res.message,flush=True);evaluate(res.x,True)
if __name__=='__main__':solve(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
