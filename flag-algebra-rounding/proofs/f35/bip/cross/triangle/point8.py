"""Triangle-free F35. Fix vertex 0 and sample 7 more. Integer counts."""
from pathlib import Path
import numpy as np,sys,os,time
from itertools import combinations,permutations
from math import comb,factorial
from scipy import sparse as sp
here=Path(__file__).resolve().parent
def bit(i,j):return 1<<(comb(max(i,j),2)+min(i,j))
def sub(h,p):
 z=np.zeros_like(h)
 for i,j in combinations(range(len(p)),2):
  z+=bit(i,j)*((h&bit(p[i],p[j]))!=0)
 return z
def reps():
 H=np.array([sum((((a[1+j//6]-63)>>(5-j%6))&1)<<j for j in range(28)) for a in (here/'hosts.g6').read_bytes().splitlines()],dtype=np.int32)
 assert len(H)==12346
 for i,j,k in combinations(range(8),3):
  q=bit(i,j)|bit(i,k)|bit(j,k)
  H=H[(H&q)!=q]
 assert len(H)==410
 a=np.concatenate([sub(H,(i,)+tuple(j for j in range(8) if j!=i))for i in range(8)])
 ans=a.copy()
 for p in permutations(range(1,8)):ans=np.minimum(ans,sub(a,(0,)+p))
 return np.unique(ans)
def perm(H):
 return np.stack([sub(H,(0,)+p)for p in permutations(range(1,8))],axis=1).ravel()
def canon(V,n,r): # fixed first r, permute others
 X=np.unique(V); C=X.copy()
 for p in permutations(range(r,n)):
  C=np.minimum(C,sub(X,tuple(range(r))+p))
 ret=np.full(X.max()+1,-1,dtype=np.int32);ret[X]=C
 return ret
def Fmask():
 F=np.zeros(32768,dtype=np.int32)
 for p in permutations(range(6)):F[sum(bit(p[i],p[j])for i,j in [(0,2),(0,4),(0,5),(1,2),(1,3),(1,5)])]=1
 assert F.sum()==180
 return F
def obj(H):
 P=perm(H); n=len(H); row=np.repeat(np.arange(n,dtype=np.int32),5040)
 print('rooted hosts',n,len(P),flush=True)
 A=[]
 for m in (2,4,6):
  k=(8-m)//2;r=P%bit(0,m); c=canon(r,m,1)
  idx=np.where(r==c[r])[0]; rr=r[idx];G=P[idx]
  x=G%bit(0,m+k)
  y=sub(G,tuple(range(m))+tuple(range(m+k,8)))
  f=canon(np.r_[x,y],m+k,m)
  x,y=f[x]//bit(0,m),f[y]//bit(0,m)
  i,j=np.minimum(x,y),np.maximum(x,y)
  order=np.argsort(rr); u,st=np.unique(rr[order],return_index=True)
  for root,ix in zip(u,np.split(order,st[1:])):
   keys=np.unique(np.r_[i[ix],j[ix]])
   t=len(keys); a,b=np.searchsorted(keys,i[ix]),np.searchsorted(keys,j[ix])
   g=sp.coo_matrix((np.ones(len(a),dtype=np.int32),(row[idx[ix]],a*(2*t+1-a)//2+b-a)),shape=(n,t*(t+1)//2)).tocsr()
   mult=np.count_nonzero(c==root)
   A.append((str(m)+'_'+str(root),g*mult,*np.triu_indices(t),keys))
  print('roots',m,len(u),'tot dim',sum(len(v[-1])for v in A),'nnz',sum(v[1].nnz for v in A),flush=True)
  del x,y,g,idx,rr,G,i,j,order
 F=Fmask();x=P%32768;y=sub(P,tuple(range(1,7)))
 b0=F[x].reshape(n,-1).sum(1)
 D=[]
 def bank(key,val):
  a,ii=np.unique(key,return_inverse=True)
  z=sp.coo_matrix((val.astype(np.int32),(row,ii.ravel())),shape=(n,len(a))).tocsr()
  z.eliminate_zeros(); D.append(z)
 def one(a):return ((P&a)!=0).astype(np.int32)
 # information besides d(0) or d(1)
 for r,l in [(1,0),(2,1)]:
  v=P%(1<<21);keys=canon(v,7,r)[v]
  bank(keys,one(bit(l,7)));bank(keys,np.ones_like(P))
  print('degree bank',l,D[-2].shape,D[-1].nnz,flush=True)
 # vertex 0 lies in F with probability Lambda, after revealing its relations to 6,7
 # likewise vertex 1 after revealing 0,7
 for v,q in [(sub(P,(0,6,7)),x),(sub(P,(0,1,7)),y)]:
  bank(v,F[q]);bank(v,np.ones_like(P))
 # Necessary pair-optimality: effect of toggling pair 01, or 12, with two extra observations.
 bank(sub(P,(0,1,6,7)),F[x]-F[x^1])
 bank(sub(P,(0,1,2,7)),F[y]-F[y^1])
 print('banks', [w.shape[1]for w in D],flush=True)
 return A,D,b0

