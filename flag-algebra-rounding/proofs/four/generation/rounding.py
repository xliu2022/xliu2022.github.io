"""Round the reduced Cholesky factors and select 824 correction coordinates."""
from pathlib import Path
import pickle
import numpy as np
from scipy import linalg
from model import load, R, TARGET, initialize
from time import time
from math import sqrt
def main():
 data,bs=load();sel=np.flatnonzero(np.load('lev.npy')<3)
 w=np.array([1,R,R*R]);rel=np.load('relations.npy')[sel]@w
 _,_,tail=linalg.qr(rel.T,pivoting=True,mode='economic');tail=tail[:11];main=np.setdiff1d(np.arange(len(sel)),tail)
 with open('kernels.pkl','rb') as f:basis=pickle.load(f)
 trial=np.load('dr-trial.npz')['q']; offset=0; factors={};dirs=[];cols=[];margin=1;maxEr=0
 residual=data['nind']/70-TARGET
 tick=time();allqs=[]
 for b in bs:
    a=initialize(b,offset);z=trial[offset:offset+a.shape[1]]/b.scale/b.norms;offset+=a.shape[1]
    Q=np.empty((len(b.codes),)*2);Q[b.ii,b.jj]=Q[b.jj,b.ii]=z
    den,free,raw=basis[b.t]
    E=np.asarray(raw/den,dtype=float)@w
    if not len(free):allqs.append(Q*0);continue
    X=Q[np.ix_(free,free)];alpha=linalg.eigvalsh(X,subset_by_index=[0,0])[0]
    margin=min(margin,alpha);maxEr=max(maxEr,abs(Q-E@X@E.T).max())
    allqs.append(E@X@E.T)
    ca=b.pair[sel].tocoo();n=len(b.codes);used=np.unique(np.r_[ca.col//n,ca.col%n])
    if not len(used):continue
    live=np.flatnonzero(abs(E[used]).max(axis=0)>1e-12)
    if not len(live):continue
    P=E[np.ix_(used,live)];pair=b.pair[sel][:,(used[:,None]*n+used).ravel()]
    ii,jj=np.triu_indices(len(live));C=np.empty((len(sel),len(ii)))
    for i in range(0,len(sel),120):
        op=pair[i:i+120].toarray().reshape(-1,len(used),len(used))/40320
        v=P.T@op@P;v=v+v.transpose(0,2,1)
        C[i:i+120]=v[:,ii,jj]/np.where(ii==jj,2,1)
    norm=np.max(abs(C),axis=0)
    for j in np.flatnonzero(norm>1e-11):dirs.append((b.t,int(live[ii[j]]),int(live[jj[j]])))
    cols.append(C[main][:,norm>1e-11])
 C=np.hstack(cols);print('column shape',C.shape,'min eig',margin,'E error',maxEr,flush=True)
 # Apply the minimum-Frobenius correction numerically before factor rounding.
 for b,Q in zip(bs,allqs):residual-=b.pair@Q.ravel()/40320
 g=np.load('cross.npy')[sel];lam=linalg.pinvh(g,rtol=1e-12)@residual[sel]
 print('pre-correction residual',max(abs(residual[sel])),'size',sqrt(residual[sel]@lam),flush=True)
 tick=time()
 for b,Q in zip(bs,allqs):
    den,free,raw=basis[b.t]
    if not len(free):continue
    E=np.asarray(raw/den,dtype=float)@w
    # QR is evaluated only for the numerical initial point.
    U,_=linalg.qr(E,mode='economic');P=U@U.T
    a=(b.pair[sel].T@lam).reshape(Q.shape);Q=Q+P@(a+a.T)@P/(2*40320*b.scale**2)
    X=Q[np.ix_(free,free)];X=(X+X.T)/2
    alpha=linalg.eigvalsh(X,subset_by_index=[0,0])[0];assert alpha>0
    k=int(np.ceil(-np.log2(alpha/2)))
    # Use a dyadic denominator common to all factors and all explicit margins.
    D=2**48
    assert k<=96
    L=linalg.cholesky(X-(2.**(-k))*np.eye(len(free)),lower=True)
    factors[b.t]=(k,np.rint(L*D).astype(np.int64))
 with open('factors.pkl','wb') as f:pickle.dump(factors,f,protocol=5)
 print('factor time',time()-tick,flush=True)
 # Reduce the QR cost using independent column bases in batches.
 ids=np.arange(C.shape[1])
 # Prioritize corrections in matrices with an ample interior margin.
 weights=np.array([min(1.,2.**(-factors[t][0])*5000) for t,i,j in dirs])
 def compress(ix,nkeep):
    _,_,p=linalg.qr(C[:,ix]*weights[ix],mode='economic',pivoting=True,check_finite=False)
    return ix[p[:nkeep]]
 rng=np.random.default_rng(44)
 ids=rng.permutation(ids)
 while len(ids)>5500:
    ids=np.concatenate([compress(ids[i:i+4000],1000) for i in range(0,len(ids),4000)])
 ids=compress(ids,824);M=C[:,ids];V=linalg.inv(M);err=np.linalg.norm(np.eye(824)-M@V,np.inf)
 print('chosen inverse norm',np.linalg.norm(V,np.inf),'resid',err,flush=True)
 np.savez('choice.npz',hosts=sel[main],tail=sel[tail],directions=np.array([dirs[i] for i in ids]),B=M,V=V)
if __name__=='__main__':main()
