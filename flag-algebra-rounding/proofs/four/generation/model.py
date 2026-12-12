"""The sparse order-eight product table and its block coordinates."""
import pickle
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

R=2**(1/3)
TARGET=(14*R-11)/192


class Block:
    def __init__(self,tag,hosts,entries,vectors):
        self.t=int(tag)
        self.codes=np.unique(entries[:,1:3])
        n=len(self.codes)
        i=np.searchsorted(self.codes,entries[:,1])
        j=np.searchsorted(self.codes,entries[:,2])
        self.pair=sparse.csr_matrix((entries[:,3],(hosts,i*n+j)),shape=(6431,n*n))
        self.ext=np.zeros((len(vectors),n,3),dtype=np.int32)
        for pos,values in enumerate(vectors):
            self.ext[pos,np.searchsorted(self.codes,values[:,0])]=values[:,1:]

    def moments(self):
        return self.ext@np.array([1,R,R*R])


def load():
    data=np.load('hosts.npz')
    cache=Path('blocks.pkl')
    if cache.is_file():
        with cache.open('rb') as f:
            return data,pickle.load(f)
    vectors={}
    raw=np.fromfile('roots.bin',dtype=np.int32)
    pos=0
    while pos<len(raw):
        tag,n=raw[pos:pos+2]
        pos+=2
        vectors.setdefault(tag,[]).append(raw[pos:pos+4*n].reshape(-1,4))
        pos+=4*n
    raw=np.fromfile('all.bin',dtype=np.int32)
    pos=0
    rows=[]
    entries=[]
    for h in range(len(data['graphs'])):
        n=raw[pos]
        pos+=1
        entries.append(raw[pos:pos+4*n].reshape(-1,4))
        rows.append(np.full(n,h,dtype=np.int32))
        pos+=4*n
    assert pos==len(raw)
    entries=np.vstack(entries)
    rows=np.concatenate(rows)
    order=np.argsort(entries[:,0],kind='stable')
    entries,rows=entries[order],rows[order]
    tags,starts=np.unique(entries[:,0],return_index=True)
    blocks=[Block(tag,h,v,vectors.get(tag,())) for tag,h,v in
            zip(tags,np.split(rows,starts[1:]),np.split(entries,starts[1:]))]
    with cache.open('wb') as f:
        pickle.dump(blocks,f,protocol=5)
    return data,blocks


def initialize(block,offset):
    n=len(block.codes)
    i,j=np.triu_indices(n)
    norms=np.where(i==j,1.,np.sqrt(2.))
    table=block.pair[:,i*n+j].astype(float)/40320
    scale=max(0.01,np.sqrt(np.max(table.multiply(table).sum(axis=1))))
    rows=block.moments()
    U=linalg.orth(rows.T,rcond=1e-11) if len(rows) else np.empty((n,0))
    block.ii,block.jj,block.norms=i,j,norms
    block.scale,block.offset,block.U=scale,offset,U
    block.proj=np.eye(n)-U@U.T
    return table.multiply(1/(norms*scale)).tocsr()


def project(block,values):
    i,j=block.ii,block.jj
    n=len(block.codes)
    matrix=np.empty((n,n))
    matrix[i,j]=matrix[j,i]=values/block.norms
    U=block.U
    if U.shape[1]:
        Y=matrix@U
        Y-=.5*U@(U.T@Y)
        matrix-=Y@U.T+U@Y.T
    eigen,vectors=linalg.eigh(matrix,check_finite=False,driver='evd',overwrite_a=True)
    positive=eigen>0
    factor=vectors[:,positive]*np.sqrt(eigen[positive])
    return (factor@factor.T)[i,j]*block.norms
