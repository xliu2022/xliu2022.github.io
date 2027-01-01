from point8 import *
import pickle
def projection(H):
 a=sub(H,tuple(range(1,8)))
 c=canon(a,7,0)
 u,ids=np.unique(c[a],return_inverse=True); ids=ids.ravel()
 return u,ids
def tests(H):
 types,ids=projection(H)
 # All pairs of disjoint triples. Restrict to complete / dense bipartite splits.
 n=len(H);Q=[]
 def b(i,j):return ((H&bit(i,j))>0).astype(int)
 for a in (1,3,5):
  for c in (1,3,5):
   if c<a or a+c>7:continue
   for A in combinations(range(1,8),a):
    for C in combinations(sorted(set(range(1,8))-set(A)),c):
     if a==c and min(A)>min(C):continue
     v=sum(b(0,i)for i in A);w=sum(b(0,j)for j in C)
     k=sum(b(i,j)for i in A for j in C)
     t=(4-5*((2*v>a)|(2*w>c)).astype(int))
     ii=sum((b(i,j)for X in [A,C] for i,j in combinations(X,2)),np.zeros(n,dtype=int))
     Q.append((100*a+10*c+k,ii,t))
 masks,npair,score=np.stack(Q,axis=-1)
 use=(npair==0)&((masks%10)>0)
 key=ids[:,None]*1000+masks
 tags,col=np.unique(key[use],return_inverse=True)
 G=sp.coo_matrix((score[use],(np.where(use)[0],col.ravel())),shape=(len(H),len(tags))).tocsr()
 return tags,G

