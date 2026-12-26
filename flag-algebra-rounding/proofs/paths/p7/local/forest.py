from itertools import *
from collections import *
from math import *
from math import factorial
import numpy as np
def typ(S):
 B=[sum(abs(i-j)==1 for j in S) for i in S]
 return B.count(0),(B.count(1)//2)
def config(S):
 seen=set();atoms=[]
 for x in S:
  if x in seen:continue
  l=x;r=x
  while l-1 in S:l-=1
  while r+1 in S:r+=1
  seen.update(range(l,r+1))
  if l==r:atoms.append((l,))
  else:atoms.append((l,r))
 return tuple(sorted(atoms,key=len))
from fractions import Fraction as Q
U={(7,(0,1)):Q(1)}
N=9
def comp(n,d):
 if d==1:yield (n,)
 else:
  for i in range(n+1):
   for v in comp(n-i,d-1):yield (i,)+v
for n in range(6,2,-1):
 pats=defaultdict(lambda:defaultdict(set))
 for S in combinations(range(7),n):
  key=typ(S)
  a=config(S)
  solo=[u[0] for u in a if len(u)==1]
  pairs=[u for u in a if len(u)==2]
  for p in permutations(solo):
   for z in permutations(pairs):
    for bits in product([0,1],repeat=len(z)):
     ls=p+tuple(v for (x,y),l in zip(z,bits) for v in ((x,y) if l else (y,x)))
     nx=sorted(set(S)|{v for x in S for v in (x+1,x-1) if 0<=v<7})
     # masks w endpoint labels and 0
     m=tuple(sorted(sum((abs(y-i)==1)<<j for j,i in enumerate(ls))for y in range(7) if y not in S))
     pats[key][m].add(typ(nx))
 for key,words in pats.items():
  a=sorted({j for u in words for j in u})
  compa=np.array(list(comp(N,len(a))),dtype=np.int64)
  vals=np.zeros(len(compa),dtype=np.int64)
  for t,ends in words.items():
   k=t.count(0)
   q=max(U[7-k,e]for e in ends)
   pw=np.ones(len(compa),dtype=np.int64)
   for j,d in Counter(t).items():
    pw*=np.array([comb(i,d) for i in range(N+1)],dtype=np.int64)[compa[:,a.index(j)]]
   assert int(max(pw))<=9**4 and int(max(vals))<2**50
   vals+=ceil(q*100000)*pw
  U[n,key]=Q(int(max(vals)),100000*comb(N,7-n))
  assert U[n,key]<=1
  gamma=U[n,key]*8**(7-n)/factorial(7-n)
  print(n,key,gamma,float(gamma));assert gamma<=({3:317,4:159,5:24,6:8}.get(n,1000))
