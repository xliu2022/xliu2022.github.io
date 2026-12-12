"""Refine the Gram matrices by relaxed Douglas--Rachford projections."""
import os,sys,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import linalg,sparse
from model import load,Block,TARGET
from model import initialize,project
def fullgram(bs,matrices):
    result=np.zeros((6431,6431));tick=time.time()
    for b,A in zip(bs,matrices):
        active=np.flatnonzero(np.diff(b.pair.indptr));n=len(b.codes);m=len(active)
        if not b.U.shape[1]:
            a=A[active];G=(a@a.T).toarray()
        else:
            U=b.U
            # Use the thin coordinates to remove components in the moment row span.
            a=A[active];G=(a@a.T).toarray()
            T=np.empty((m,n*U.shape[1]));V=np.empty((m,U.shape[1]**2))
            for j in range(0,m,96):
                sl=active[j:j+96];w=b.pair[sl].toarray().reshape(-1,n,n)/(2*40320*b.scale)
                z=(w+w.transpose(0,2,1))@U
                T[j:j+len(sl)]=z.reshape(len(sl),-1)
                V[j:j+len(sl)]=(U.T@z).reshape(len(sl),-1)
            G-=2*(T@T.T);G+=V@V.T
        result[np.ix_(active,active)]+=G
        if b.t>>16!=6 or (bs.index(b)%20==0):print('gram',b.t,round(time.time()-tick,1),flush=True)
    np.save('full-gram.npy',result)
    return result
def go(delta,slack,slackscale,its):
    d,bs=load();sharp=np.load('lev.npy')<3;other=~sharp;d=d['nind']/70-TARGET
    tables=[];off=0
    for b in bs:
        a=initialize(b,off);tables.append(a);off+=a.shape[1]
    A=sparse.hstack(tables,format='csr');AT=A.T.tocsr()
    if not os.path.exists('full-gram.npy'):G=fullgram(bs,tables)
    else:G=np.load('full-gram.npy')
    del tables
    cross=np.load('cross.npy');print('cross check',abs(cross-G[:,sharp]).max(),flush=True)
    eig,U=linalg.eigh(cross[sharp]);null=U[:,eig<1e-10]
    si=np.flatnonzero(sharp)
    G[np.ix_(si,si)]+=null@null.T
    G.flat[::len(G)+1]+=slackscale**2*other
    L=linalg.cho_factor(G,check_finite=False);del G
    pool=ThreadPoolExecutor(8)
    groups=[[] for _ in range(8)];cost=np.zeros(8)
    for b in sorted(bs,key=lambda b:-len(b.codes)):
        k=cost.argmin();groups[k].append(b);cost[k]+=len(b.codes)**2.5
    def transform(v,psd):
        out=np.empty_like(v)
        def group(gr):
            for b in gr:
                sl=slice(b.offset,b.offset+len(b.ii));vec=v[sl]
                if psd:out[sl]=project(b,vec);continue
                if not b.U.shape[1]:out[sl]=vec;continue
                i,j=b.ii,b.jj;V=np.empty((len(b.codes),len(b.codes)));V[i,j]=V[j,i]=vec/b.norms
                Y=V@b.U;Y-=.5*b.U@(b.U.T@Y)
                V-=Y@b.U.T+b.U@Y.T
                out[sl]=V[i,j]*b.norms
        list(pool.map(group,groups));return out
    margin=delta*np.concatenate([b.proj[b.ii,b.jj]*b.norms for b in bs])
    drhs=d-A@margin-slack*other
    q=np.load('jet-trial.npz')['q']-margin
    s=np.where(other,drhs-A@q,0)/slackscale
    init=os.path.exists('dr-state.npz')
    if init:
        save=np.load('dr-state.npz');q=save['q'];s=save['s']
    tick=time.time();best=1
    for it in range(its):
        v=transform(q,True);z=np.maximum(0.,s)*other
        rhs=drhs-A@(2*v-q)-slackscale*(2*z-s)
        lam=linalg.cho_solve(L,rhs,check_finite=False)
        correction=transform(AT@lam,False)
        q+=1.6*(v-q+correction)
        s+=1.6*(z-s+slackscale*lam*other)
        actual=A@v-drhs
        err=max(np.max(abs(actual[sharp])),max(actual[other]))
        if err<best and (it%15==0 or err<1e-9):
            best=err;np.savez('dr-trial.npz',q=v+margin,err=err,delta=delta,slack=slack)
        if it%40==0:
            print('DR',it,round(time.time()-tick,1),'error',err,'best',best,'sharp',max(abs(actual[sharp])),'outside',max(actual[other]),'whitened',np.linalg.norm((U[:,eig>=1e-10].T@actual[sharp])/np.sqrt(eig[eig>=1e-10])),flush=True)
        if it%200==199:np.savez('dr-state.npz',q=q,s=s)
        if err<1e-11:break
if __name__=='__main__':go(float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))
