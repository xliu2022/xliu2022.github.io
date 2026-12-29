"""Rooted envelope, allowing arbitrary adjacency to all twelve classes."""
from fractions import Fraction as Q
import numpy as np
from itertools import combinations as C,product,permutations
from functools import lru_cache
from collections import Counter
from math import isqrt,comb,prod
from pathlib import Path
if not __debug__:raise ValueError("Use without -O")
a,b,c,p=[Q(i,10**30) for i in [245752693193964558698730951179,305329998821230738239468275932,187654007570781085920453219855,550742619792644655308429171315]]
e=1-a-b-2*c;d=c
wt=[a,b,c,d,e]
N=10**30
s=Q(3*N+isqrt(3*N*N),6*N)
wt12=wt[:4]+[e*s/4]*4+[e*(1-s)/4]*4
G={(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)}
def adj(i,j):return tuple(sorted((i,j)))in G
def kernel(i,j):
 if j<i:i,j=j,i
 if i>=4:return int(i//4!=j//4 or i^j==1)
 if (i,j)==(0,1):return p
 return int((i,j)in [(0,0),(0,2),(0,3),(2,3)])
def basecolor(i,j):return kernel(i,j) if min(i,j)<4 else None
@lru_cache(None)
def little(E):
 # Unconditioned probability of the induced pattern within E.
 x=Q(0)
 for L in product(range(4,12),repeat=len(E)):
  if all(kernel(L[i],L[j])==adj(E[i],E[j])for i,j in C(range(len(E)),2)):
   x+=prod(s/4 if k<8 else (1-s)/4 for k in L)
 return x
def assignments(I):
 J=tuple(t for t in range(6)if t not in I)
 for P in product(range(5),repeat=len(J)):
  z=Q(1)
  for i,j in C(range(len(J)),2):
   r=basecolor(P[i],P[j])
   if r!=None:
    z*=r if adj(J[i],J[j])else 1-r
    if z==0:break
  if z:
   t=tuple(i for i,h in zip(J,P)if h==4)
   yield J,P,t,z*prod(wt[l]for l in P)
def rooted(high):
 U=Counter();V=Counter()
 for h in range(6):
  for J,P,E,z in assignments((h,)):
   z*=60
   if not little(E):continue
   r=tuple(sum(y==k and adj(h,j) for j,y in zip(J,P))for k in range(5))
   l=tuple(P.count(k)-r[k]for k in range(5))
   if len(E)>1 and r[4]==0:
    z*=little(E)
    l=l[:4]+(0,)
   if not high and len(E)==2 and r[4]==1:
    # At most .60 of the small-side vertices miss any fixed vertex.
    x,y=E
    if not adj(x,y):
     z*=Q(3,5)
     l=l[:4]+(0,)
   U[r,l]+=z
   if any(r[:4]):V[r,l]+=z
   elif len(E)<=1:
    V[r,l]+=z
    V[r,(0,0,0,0,l[4])]-=z
 return U,V
S=10**14
def bern(U,V):
 D=[max(r[i]+l[i]for r,l in U) for i in range(5)]
 print('degrees',D,'terms',len(U),len(V))
 ans=[]
 for data in [U,V]:
  A=np.zeros(tuple(i+1 for i in D),dtype=object)
  for (r,l),val in data.items():
   k=val
   for u,v,n in zip(r,l,D):
    k=np.multiply.outer(k,[Q(comb(n-u-v,i-u),comb(n,i)) if i>=u else Q(0)for i in range(n+1)])
   A+=k
  assert max(map(abs,A.ravel()))<8
  ans.append(np.array([[int(x*S//1)-2,int(-(-x*S//1))+2]for x in A.ravel()],dtype=np.int64).reshape(A.shape+(2,)))
 return np.stack(ans,-2)
def split(m,i):
 u=m.swapaxes(i,0)
 l=[];r=[]
 while len(u):
  l.append(u[0]);r.append(u[-1])
  u=u[1:]+u[:-1];u[...,1]+=1;u>>=1
 return [np.stack(v).swapaxes(i,0)for v in (l,r[::-1])]
def diff(m,i):
 u=m.swapaxes(i,0)
 return (u[1:]-u[:-1,...,::-1]).swapaxes(i,0)
def check(m,high):
 cnt=Counter();goal=7596419268663
 target=((1,p,1,1,0),(p,0,0,0,0),(1,0,0,1,0),(1,0,1,0,0))
 def visit(m,h,x):
  cnt[h]+=1
  U,V=m[...,0,:],m[...,1,:]
  if U[...,1].max()<goal or V[...,1].max()<0:return
  if h%5==0 and h>=10:
   d=2**(h//5)
   # A match at the exterior face has all four outer coordinates equal to zero.
   if x[:4]==[0]*4 and all(diff(V,i)[...,1].max()<0 for i in range(4)):
    cnt[-1]+=1;return
   assert abs(p*d-round(p*d))>Q(1,10**10)
   for k,T in enumerate(target):
    if not all(a<=d*b<=a+1 for a,b in zip(x,T)):continue
    if all((diff(U,i)[...,1].max()<0 if b==0 else diff(U,i)[...,0].min()>0)if b!=p else diff(diff(U,i),i)[...,1].max()<0 for i,b in enumerate(T)):
     cnt[-2-k]+=1;return
  if h>=70:
   print('loose',h,[u/2**14 for u in x],U[...,1].max()/S,V[...,1].max()/S);raise AssertionError()
  i=h%5
  for j,t in enumerate(split(m,i)):
   if h==4 and j!=high:continue
   w=x[:];w[i]=2*w[i]+j
   visit(t,h+1,w)
 visit(m,0,[0]*5)
 print('visited',sum(k for i,k in cnt.items()if i>=0),'depth',max(cnt),'local',[cnt[-i]for i in range(1,6)])
if __name__=='__main__':
 for high in [0,1]:
  U,V=rooted(high)
  check(bern(U,V),high)
 print("PASS two root envelopes")

