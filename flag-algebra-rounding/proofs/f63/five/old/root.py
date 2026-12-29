from itertools import product,combinations
from collections import Counter
F={(0,1),(0,2),(0,3),(0,5),(1,2),(1,3),(4,5)}
def adj(i,j):
 return i!=j and (i//5==j//5 or i%5==j%5)
ix=list(range(5))+list(range(6,10))
rows=Counter()
for r in range(6):
 I=[i for i in range(6) if i!=r]
 for p in product(ix,repeat=5):
  if all(adj(p[i],p[j])==((I[i],I[j]) in F) for i,j in combinations(range(5),2)):
   rows[tuple(sorted((k,(min(i,r),max(i,r)) in F) for i,k in zip(I,p)))]+=1
print('rooted terms',len(rows),max(Counter(i for i,e in p).most_common()[0][1] for p in rows))
print(Counter(tuple(sorted((sum(e for i,e in p if i==j),sum(not e for i,e in p if i==j))for j in ix if sum(i==j for i,e in p)>1)) for p in rows))
from math import prod
from local import low,high
assert all(len({e for k,e in p if k==i})<=1 for i in ix for p in rows)
clones=[tuple(adj(i,j) for j in ix) for i in ix]
m={i:(1+int(low[i]*10**11)) for i in ix}
assert all(m[i]>=high[i]*10**11 for i in ix)
def upper(q):
 return 60*sum(v*prod(m[i] for i,e in p) for p,v in rows.items() if all(q[ix.index(i)]==e for i,e in p))
z=max((upper(q),q) for q in product(range(2),repeat=9) if q not in clones)
print('nonclone upper',z[0],z[1])
print('minimum hamming',min(sum(x!=y for x,y in zip(u,v)) for u,v in combinations(clones,2)))
assert len(set(clones))==9
assert min(sum(x!=y for x,y in zip(u,v)) for u,v in combinations(clones,2))==3
assert z[0]<81953*10**50
print('every non-clone root < 0.081953')
# Independent labelled embeddings against ten cells, without using
# the displayed density formula to generate them.
from local import A
from fractions import Fraction as Q
maps=Counter()
def extend(p):
 j=len(p)
 if j==6:
  maps[tuple(sorted(p))]+=1
  return
 for k in range(10):
  if all(adj(a,k)==((i,j) in F) for i,a in enumerate(p)):
   extend(p+[k])
extend([])
assert len(A)==240 and maps=={tuple(sorted(p)):1 for p in A}
assert max(high)<Q(19,100) and min(low[i] for i in ix)>Q(8,100)
gap=Q('0.0079')
delta=Q('0.0004')
eta=Q('4e-10')
m=eta/delta
assert gap/(5*Q('0.19'))>Q('0.008')
assert 6*(gap*delta/(delta+Q('0.19'))-10*eta-10*m)-15*m>Q('0.00002')
assert 2*(8*m+8*delta+6*eta)<Q('0.007')
print('240 exact monomials and local constants verified at ordered L1 radius 4e-10.')
