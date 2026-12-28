"""Four decoding rules on six roots for the pentagonal prism."""
from itertools import combinations,permutations
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
data=Path(__file__).resolve().parent/'data'
def bit(i,j):return 1<<(max(i,j)*(max(i,j)-1)//2+min(i,j))
def adj(i,j):return int(abs(i-j)==5 or (i//5==j//5 and abs(i-j) in (1,4)))
sets=[(0,1,2,3,4,5),(0,1,2,3,4,5),(0,1,2,3,6,7),(0,1,2,5,6,7)]
def map6(H,case):
 S=sets[case];m=6 if case else 5
 lookup=np.full((32768,64),-1,dtype=np.int16)
 rule=np.full(64,10,dtype=int)
 for i in range(10):
  for x in range(2):
   k=sum((x if v==i else adj(v,i))<<j for j,v in enumerate(S[:m]))
   assert rule[k] in (10,i);rule[k]=i
 assert sum(rule<10)==10+m
 G=np.array([[adj(i,j) if max(i,j)<10 else 0 for i in range(11)]for j in range(11)])
 v=np.arange(64)
 for p in permutations(range(6)):
  g=sum(bit(p[i],p[j])*adj(S[i],S[j])for i,j in combinations(range(6),2))
  labels=rule[sum((((v>>p[i])&1)<<i)for i in range(m))]
  old=lookup[g]
  if old[0]!=-1:
   assert np.array_equal(old==10,labels==10) and np.array_equal(old[:,None]==old,labels[:,None]==labels)
   assert np.array_equal(G[old[:,None],old],G[labels[:,None],labels])
  lookup[g]=labels
 out=np.zeros((len(H),10),dtype=np.int64)
 for a,b in combinations(range(8),2):
  p=[i for i in range(8)if i not in (a,b)]
  g=sum(bit(i,j)*((H&bit(p[i],p[j]))!=0)for i,j in combinations(range(6),2))
  x,y=[lookup[g,sum((1<<j)*((H&bit(v,w))!=0)for j,w in enumerate(p))]for v in (a,b)]
  both=(x>=0)&(x<10)&(y<10)
  out[:,4]+=(x==10)&(y==10)
  out[:,0]+=(x>=0);out[:,1]+=(x==10).astype(int)+(y==10)
  out[:,2]+=both&(x!=y)&(G[x,y]!=((H&bit(a,b))!=0))
  k=np.minimum(abs((x%5)-(y%5)),5-abs((x%5)-(y%5)))+5*(x//5!=y//5)
  for i,j in enumerate([1,2,5,6,7]):out[:,5+i]+=both&(k==j)&(G[x,y]!=((H&bit(a,b))!=0))
  out[:,3]+=10*(both&(x==y))-both
 return out
def all6():
 a=(data/'hosts.g6').read_bytes()
 H=np.array([sum((((v[1+i//6]-63)>>(5-i%6))&1)<<i for i in range(28))for v in a.splitlines()])
 return np.stack([map6(H,k)for k in range(4)])
