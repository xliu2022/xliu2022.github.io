from coeff import *
from itertools import permutations
import collections
# Confirm p(H,U)=5/32 for E filled with join
def checkE():
 H={1,2,4,5,12,15}
 g=[0,1,2,4,5]
 def ads(i,j):
  return i//4!=j//4 or i^j==1
 def count(g,isE):
  R=Counter()
  for t in product(range(8),repeat=len(g)):
   if all(ads(t[i],t[j])==(10*g[i]+g[j] in H)for i,j in combinations(range(len(g)),2)):
    R[sum(v<4 for v in t)]+=1
  return R
 assert count(range(6),1)==Counter()
 z=count(g,1)
 print('E',z)
 assert z==Counter({1:32,4:32})
if __name__=='__main__':checkE()
