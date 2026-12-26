"""Structural checks independent of the marked-edge count."""
from itertools import combinations
from collections import Counter
if not __debug__:raise RuntimeError
def edge(i,j):return (i-j)%8 in (1,7)
for n in (7,8):
 for k in range(2,n):
  for group in combinations(range(n),k):
   assert any(len({edge(i,j)for j in group})==2 for i in range(n)if i not in group)
freq=Counter()
def explore(C,bad):
 i=len(C)
 if i<8:
  for c in range(8):
   t=bad+[(i,j)for j,d in enumerate(C) if d!=c and edge(c,d)!=edge(i,j)]
   if len(t)<=3:explore(C+[c],t)
  return
 b=len(bad)
 if b==0:
  assert len(set(C)) in (1,8)
  return
 common=set.intersection(*(set(x)for x in bad))
 # A triangle would have no common site and no disjoint pair.
 if not common:assert any(set(x).isdisjoint(y)for x,y in combinations(bad,2))
 assert b>1
 if common:
  for j in common:assert len(set(C[:j]+C[j+1:]))in (1,7)
 freq[b,bool(common)]+=1
explore([0],[])
print('PASS P7 and C8 prime. C8 words by (cost, star)',sorted(freq.items()))
assert freq[2,False]>0

