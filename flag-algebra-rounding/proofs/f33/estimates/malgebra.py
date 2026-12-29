from itertools import combinations as C, permutations as P
from functools import lru_cache
import numpy as np
if not __debug__:raise RuntimeError('Need assertions')
def pairs(n):return [(i,j)for j in range(n) for i in range(j)]
e=pairs(6);E={p:i for i,p in enumerate(e)}
def id(i,j):return E[tuple(sorted((i,j)))]
def decode(n,F):return np.array([[(F>>id(i,j))&1 if i!=j else 0 for i in range(n)]for j in range(n)],np.int64)
def permute(g,p):return sum(int(g[p[i],p[j]])<<h for h,(i,j) in enumerate(pairs(len(p))))
@lru_cache(None)
def orbit(n,k=0):
 used={};rep=[]
 for x in range(1<<(n*(n-1)//2)):
  if x in used:continue
  rep.append(x);g=decode(n,x)
  for w in P(range(k,n)):used[permute(g,tuple(range(k))+w)]=len(rep)-1
 return rep,np.array([used[i]for i in range(len(used))])
@lru_cache(None)
def bip(n):
 return {sum((((s>>i)^(s>>j))&1)<<h for h,(i,j)in enumerate(pairs(n)))for s in range(2**(n-1))}
def make():
 hosts,_=orbit(6); N=len(hosts);assert N==156
 perms=np.array(list(P(range(6))))
 A=np.stack([decode(6,x)for x in hosts])
 def code(cols):
  return sum(A[:,perms[:,cols[i]],perms[:,cols[j]]] << h for h,(i,j) in enumerate(pairs(len(cols))))
 v=code(range(6)); y=v&1023
 def iso(i):return 1+max(max(p)for p in i),sum(1<<id(*p)for p in i)
 pats=[(2,0),(3,3),(4,3),(5,iso([(0,1),(0,2),(0,3),(0,4),(1,2),(1,3)])[1]),(6,iso([(0,1),(0,2),(0,3),(0,4),(1,2),(1,3)])[1])]
 vals=[]
 for n,F in pats:
  _,z=orbit(n);vals.append((z[v%len(z)]==z[F]).sum(axis=1))
 vals.append((((v&1)*2-1)*(((v>>1)&1)*2-1)).sum(1))
 vals.append((((v^(v>>1)^(v>>2))&1)).sum(1))
 vals=np.array(vals)
 good=np.array([x in bip(6)for x in hosts]);assert good.sum()==4
 # Rooted 5-graph localizations.
 ids,which=orbit(5,1)
 ds=(v>>10)&1
 out=[]
 for m in ids:
  if m in bip(5):continue
  yes=which[y]==which[m]
  out.append([yes.sum(axis=1),(yes*ds).sum(axis=1)])
 # Gram terms for ordered extensions, canonical root labelling by restriction only.
 G=[]
 for k in [0,2,4]:
  t=(6+k)//2; dim=2**(t*(t-1)//2-k*(k-1)//2);base=2**(k*(k-1)//2)
  for tau in orbit(k)[0] if k else [0]:
   l=(v//base)%dim
   r=code([*range(k),*range(t,6)])//base
   host,p=np.nonzero((v%base)==tau)
   data=np.zeros((N,dim,dim),np.int64)
   np.add.at(data,(host,l[host,p],r[host,p]),1)
   assert np.array_equal(data,data.transpose(0,2,1))
   T=np.eye(dim,dtype=np.int64);support=[i for i in range(dim) if tau+base*i in bip(t)]
   if support:
    h=support[0]
    T[h,support[1:]]=-1
    T=np.delete(T,h,axis=1)
   G.append(T.T@data@T)
 return hosts,vals,good,np.array(out),G
if __name__=='__main__':
 hosts,v,g,D,G=make()
 print(v[:,g],D.shape,[len(t[0])for t in G])
