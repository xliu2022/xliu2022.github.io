"""Structural checks independent of the marked-edge count."""
from itertools import combinations
from collections import Counter
if not __debug__:raise RuntimeError
def edge(i,j):return (i-j)%9 in (1,8)
for n in (8,9):
 for k in range(2,n):
  for group in combinations(range(n),k):
   assert any(len({edge(i,j)for j in group})==2 for i in range(n)if i not in group)
freq=Counter()
def explore(C,bad):
 i=len(C)
 if i<9:
  for c in range(9):
   t=bad+[(i,j)for j,d in enumerate(C) if d!=c and edge(c,d)!=edge(i,j)]
   if len(t)<=3:explore(C+[c],t)
  return
 b=len(bad)
 if b==0:
  assert len(set(C)) in (1,9)
  return
 common=set.intersection(*(set(x)for x in bad))
 # A triangle would have no common site and no disjoint pair.
 if not common:assert any(set(x).isdisjoint(y)for x,y in combinations(bad,2))
 assert b>1
 if common:
  for j in common:assert len(set(C[:j]+C[j+1:]))in (1,8)
 if b==2 and not common:
  # A fresh vertex seeing the correct cross-group bits cannot cover every class.
  def possible(k,h):
   return all(h==j or c==k or edge(h,j)==edge(k,c) for j,c in enumerate(C))
  cls=sum(not any(possible(k,h)for h in range(9)) for k in range(9))
  sites=sum(not any(possible(k,h)for k in range(9)) for h in range(9))
  assert cls>=4 and sites>=4
 freq[b,bool(common)]+=1
explore([0],[])
print('PASS P8 and C9 prime. C9 words by (cost, star)',sorted(freq.items()))
assert freq[2,False]==522

