"""Local generation of both degree rows over all 5096 inequivalent rooted seven-graphs."""
from common import *
import scipy.sparse as sp
import seeds
def sub(H,S):
    return sum((((H&seeds.bit(a,b))!=0).astype('i4'))<<k
               for k,(a,b) in enumerate((a,b) for j,b in enumerate(S)for a in S[:j]))
def coeff():
    H=np.loadtxt(here.parents[1]/'branch'/'marg'/'hosts.txt',dtype='i4')
    U=seeds.hosts()
    tag=np.full(1<<21,-1,'i4')
    n=0
    for i in range(7):
        v=[k for k in range(7)if k!=i]
        pos=H[tag[sub(H,v+[i])]<0]
        ids=n+np.arange(len(pos),dtype='i4')
        for p in permutations(v):
            tag[sub(pos,p+(i,))]=ids
        n+=len(pos)
    assert n==5096 and min(tag)>=0
    labels=[];edges=[]
    for a,b in permutations(range(8),2):
        order=[j for j in range(8)if j not in (a,b)]+[b]
        labels.append(tag[sub(U,order)])
        edges.append((U&seeds.bit(a,b))!=0)
    ij=np.tile(np.arange(len(U)),56),np.concatenate(labels)
    H=sp.csr_matrix((np.ones(len(ij[0]),'i4'),ij),shape=(len(U),n))
    A=sp.csr_matrix((np.concatenate(edges).astype('i4'),ij),shape=H.shape)
    return sp.hstack([1000*A-295*H,699*H-1000*A],format='csr')
