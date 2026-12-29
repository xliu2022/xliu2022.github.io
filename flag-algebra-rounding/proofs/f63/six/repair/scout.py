from itertools import product,combinations
from collections import Counter
from math import prod
F={(0,1),(0,2),(0,3),(0,5),(1,2),(1,3),(4,5)}
def adj(i,j):
 return i!=j and (i//5==j//5 or i%5==j%5)
ix=list(range(5))+list(range(6,10))
def build(labels):
 rows=Counter()
 for r in range(6):
  I=[i for i in range(6) if i!=r]
  for p in product(labels,repeat=5):
   if all(adj(p[i],p[j])==((I[i],I[j]) in F) for i,j in combinations(range(5),2)):
    rows[tuple(sorted((k,(min(i,r),max(i,r)) in F) for i,k in zip(I,p)))]+=1
 return rows
