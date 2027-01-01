"""Rebuild the arrays from the exhaustive C++ labelled graph enumeration."""
from exact35 import *
from cycle8 import tests
def load(path):
 f=np.fromfile(path,dtype=np.int32)
 t=0;out=[]
 for i in range(2022):
  n=int(f[t]);t+=1
  out.append(np.column_stack((np.full(n,i,dtype=int),f[t:t+5*n].reshape(-1,5))))
  t+=5*n
 assert t==len(f)
 arr=np.vstack(out)
 def rows(k):
  a=arr[arr[:,1]==k]
  return a[:,[0,2,3,4,5]].T
 h,g,_,_,_=rows(99);assert np.array_equal(h,np.arange(2022)) and (np.diff(g)>0).all()
 v=np.zeros(2022,dtype=np.int64)
 a,_,_,_,c=rows(10);v[a]=c
 D=[]
 for k in range(10):
  a,t,_,_,c=rows(k)
  full=rows(k|1)[1] if k<8 else np.arange(64)
  if k>=8:
   full=np.array([sub(g,p) for p in [(0,1,2,7) if k==9 else (0,1,6,7)]])
   full=np.unique(np.r_[full.ravel(),[z for z in range(64)if all(z&b!=b for b in [7,25,42,52])]])
  tags=np.unique(full);idx=np.searchsorted(tags,t)
  assert np.array_equal(tags[idx],t)
  D.append(sp.coo_matrix((c,(a,idx)),shape=(len(g),len(tags))).tocsr())
 A=[]
 for m in [2,4,6]:
  a,r,u,w,c=rows(20+m)
  for root in np.unique(r):
   ix=r==root
   mult=len({int(sub(int(root),(0,)+p))for p in permutations(range(1,m))})
   tags=np.unique(np.r_[u[ix],w[ix]]);n=len(tags)
   x,y=np.searchsorted(tags,u[ix]),np.searchsorted(tags,w[ix])
   i,j=np.triu_indices(n)
   T=sp.coo_matrix((mult*c[ix],(a[ix],x*(2*n+1-x)//2+y-x)),shape=(len(g),len(i))).tocsr()
   A.append((str(m)+'_'+str(root),T,i,j,tags))
 a,r,w,b,c=rows(30)
 rank=np.unique(r,return_inverse=True)[1].ravel()
 # Use the full list of unmarked seven-vertex types, including those not tested.
 R=np.unique(canon(sub(g,tuple(range(1,8))),7,0)[sub(g,tuple(range(1,8)))])
 assert len(R)==107
 tags,col=np.unique(np.searchsorted(R,r)*1000+w,return_inverse=True)
 X=sp.coo_matrix((c,(a,col.ravel())),shape=(len(g),len(tags))).tocsr()
 return (g,(A,D,v)),tags,X
def compare(cache,f):
 (G,(B,E,v)),tags,X=load(f)
 H,(A,D,b0)=cache
 assert np.array_equal(G,H) and np.array_equal(b0,v)
 for k,(Y,Z) in enumerate(zip(D,E)):
  assert Y.shape==Z.shape and (Y!=Z).nnz==0,(k,Y.shape,Z.shape)
 assert len(B)==len(A)==125
 for (k,Y,i,j,t),(l,Z,p,q,u)in zip(A,B):
  assert k==l and np.array_equal(t,u) and np.array_equal(i,p) and np.array_equal(j,q) and (Y!=Z).nnz==0,k
 x,Y=tests(G)
 assert np.array_equal(tags,x) and (Y!=X).nnz==0
 print('PASS C++ vs Python: all 2022 rooted hosts, 125 square blocks, degree, density, pair and',len(tags),'odd cycle columns')

