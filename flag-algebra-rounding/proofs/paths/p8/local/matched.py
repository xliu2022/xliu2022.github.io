from three import *
from functools import lru_cache
from fractions import Fraction as F
from math import *
import numpy as np
def enum():
 P=defaultdict(dict)
 for w in gen(8,lambda i,j:(i-j)%3==0):
  E=[(i,i+1)for i in range(7)if (w[i]-w[i+1])%9 in(3,6)]
  mat=[(a,b,c,d)for (a,b),(c,d)in combinations(E,2)if b<c]
  for x,y,z,u in mat:
   for a,b,i,j in ((x,y,z,u),(z,u,x,y)):
    for t,v in [(a,b),(b,a)]:
     s=1 if (w[v]-w[t])%9==3 else -1
     l=tuple((s*(p-w[t]))%9 for p in w)
     if l[j]<l[i]:i,j=j,i
     roots=t,v,i,j
     f=tuple(int(abs(h-g)==1)for h,g in combinations(roots,2))
     r=tuple(l[h]for h in roots)
     # multinomial categories by connections to anchors in same residue
     S=tuple(tuple(sorted(sum(1<<k for k,h in enumerate(roots)if (l[h]-p)%3==0 and abs(h-q)==1)for q,b in enumerate(l)if b==p and q not in roots))for p in range(9))
     k=r,f
     P[k][S]=min(P[k].get(S,1000),len(mat))
 return P

from envelope import BETA,cap,caps,R,here
from profiles import profiles
import json,sys
if not __debug__:raise RuntimeError('enable assertions')
@lru_cache(None)
def choices(n,r):
 return np.array([np.bincount(a,minlength=r) for a in combinations_with_replacement(range(r),n)],dtype=np.int16)
@lru_cache(None)
def index(n,states,word):
 a=choices(n,len(states))
 q=np.ones(len(a),dtype=np.int64)
 for v,f in Counter(word).items():
  q*=np.asarray([comb(t,f)for t in range(n+1)])[a[:,states.index(v)]]
 return np.flatnonzero(q),q[q>0]
def evaluate(r,Fg):
 # If all four endpoints have the same residue, condition on the connections
 # to roots of the same label only. The two residue case is small enough
 # to retain the entire adjacency word.
 same=len({v%3 for v in r})==1
 n=8 if same else 4
 W={}
 for z,h in Fg.items():
  if same:
   mask=[sum(1<<i for i,b in enumerate(r)if b==j)for j in range(9)]
   z=tuple(tuple(sorted(u&mask[j]for u in row))for j,row in enumerate(z))
  W[z]=min(W.get(z,10**9),h)
 states=[tuple(sorted(set(v for c in W for v in c[j])))for j in range(9)]
 keys=[j for j,a in enumerate(states)if len(a)>1]
 size=[comb(n+len(states[i])-1,n)for i in keys]
 assert prod(size)<2000000
 pieces=[];unit=10**6;total=0
 for c,h in W.items():
  b=1;idx=[]
  denom=h
  for j,z in enumerate(c):
   if j in keys:
    i,v=index(n,states[j],z);idx.append(i)
    denom*=perm(n,len(z))
    b=np.multiply.outer(b,v)
   else:denom*=factorial(len(z))
  a=caps(tuple(len(z)+r.count(j)for j,z in enumerate(c)))
  pieces.append((np.ix_(*idx),b,a,denom))
  total+=ceil(F(max(a)*unit,denom))*int(np.max(b))
 assert total<2**62
 out=[]
 for i in range(len(BETA)):
  A=np.zeros(size,dtype=np.int64)
  for ix,b,a,denom in pieces:
   A[ix]+=ceil(F(a[i]*unit,denom))*b
  out.append(ceil(F(int(A.max()),unit)))
 return out
def add(c,labels):return [x+labels.count(j)for j,x in enumerate(c)]
def single():
 t=profiles(3,'B')[( (1,), () )]
 n=16
 rows=[]
 for a,b in product(range(n+1),repeat=2):
  s=[F(0)]*len(BETA)
  for c,(p,q)in t:
   h=F(1,prod(factorial(x)for x in c))
   for i,j,k in ((0,a,p),(3,b,q)):
    h*=F(comb(j,k)*comb(n-j,c[i]-k),comb(n,c[i]))
    if c[i]>=3:
     assert k==1 and not c[i-1] and not c[i+1]
     h/=2
   for i,v in enumerate(caps(add(c,[0,3]))):s[i]+=v*h
  rows.append(s)
 return [ceil(max(t)) for t in zip(*rows)]
def wedge():
 # If the two leaves have the same label, the number of ordered extensions
 # is divided by two for the two possible orders of the leaves.
 out={}
 for j in (3,6):
  T=profiles(3,'S')[((1,1,0),(j,))]
  out[j]=[ceil(sum(F(caps(add(c,[0,3,j]))[i],prod(factorial(v)for v in c)) for c,d in T))for i in range(len(BETA))]
 return out
def main():
 P=enum()
 rows=[evaluate(r,g)for (r,f),g in P.items()]
 v=wedge()
 data={'pair':single(),'repeat':v[3],'different':v[6],'matching':list(map(max,zip(*rows)))}
 print('assignments with roots',len(P),sum(map(len,P.values())))
 print('b',*data)
 for i,t in enumerate(BETA):print(t,*(a[i]for a in data.values()))
 if '--write' in sys.argv:(here/'residue.json').write_text(json.dumps(data,indent=1)+'\n')
 assert data==json.loads((here/'residue.json').read_text())
if __name__=='__main__':main()
