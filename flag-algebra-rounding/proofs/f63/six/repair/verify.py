from counts import *
from itertools import permutations
if not __debug__:raise RuntimeError("Enable assertions")
rows=build(range(10))
legal={tuple(adj(i,j)for j in ix)for i in ix}
bad=[(taylor(rootpoly(rows,B),5),B) for B in product(range(2),repeat=10) if tuple(B[j]for j in ix)not in legal]
pairs=[(taylor(pairpoly(rows,i,j),4,True),i,j)for i in ix for j in ix]
assert len(legal)==9 and len(bad)==1006
assert min(sum(adj(i,k)!=adj(j,k) for k in ix) for i,j in combinations(range(10),2))>=3
assert all(len(set(e for i,e in q if i==j))<=1 for q in rows for j in range(10))
