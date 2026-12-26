"""Identify P9 and the 3 possible one-chord cycles in the order-9 tables."""
from itertools import combinations
from functools import lru_cache
@lru_cache(None)
def indices(hosts):
 out={}
 for k,h in enumerate(hosts):
  if h.bit_count() not in (8,10):continue
  N=[set() for i in range(9)]
  for t,(i,j) in enumerate(combinations(range(9),2)):
   if h>>t&1:N[i].add(j);N[j].add(i)
  pos=[i for i,s in enumerate(N)if len(s)!=2]
  if len(pos)!=2:continue
  i,j=pos
  if not(len(N[i])==len(N[j])==1 or (len(N[i])==len(N[j])==3 and i in N[j])):continue
  if j in N[i]:N[i].remove(j);N[j].remove(i)
  else:N[i].add(j);N[j].add(i)
  if any(len(s)!=2 for s in N):continue
  order=[i]
  while True:
   cand=N[order[-1]]-set(order)
   if not cand:break
   order.append(min(cand))
  if len(order)==9:
   z=min(order.index(j),9-order.index(j))
   assert z not in out
   out[z]=k
 assert sorted(out)==[1,2,3,4]
 return [out[j]for j in range(1,5)]
