from itertools import product,combinations
from collections import Counter
F={(0,1),(0,2),(0,4),(0,5),(1,3),(4,5)}
def adj(i,j):
 return i==j or (i//2-j//2)%5 in (1,4)
ix=list(range(10))
rows=Counter()
for r in range(6):
 I=[i for i in range(6) if i!=r]
 for p in product(ix,repeat=5):
  if all(adj(p[i],p[j])==((I[i],I[j]) in F) for i,j in combinations(range(5),2)):
   rows[tuple(sorted((k,(min(i,r),max(i,r)) in F) for i,k in zip(I,p)))]+=1
print('rooted terms',len(rows),max(Counter(i for i,e in p).most_common()[0][1] for p in rows))
print(Counter(tuple(sorted((sum(e for i,e in p if i==j),sum(not e for i,e in p if i==j))for j in ix if sum(i==j for i,e in p)>1)) for p in rows))
from math import prod
clones=[tuple(2*int(adj(i,j))for j in ix)for i in ix]
from local import h
w=[q+1 for q in h for _ in range(2)]
V=[0]*3**10
for p,v in rows.items():
 A=Counter(p)
 B={0:1}
 for i in ix:
  a,b=A[(i,False)],A[(i,True)]
  c={(0,0):[2,2,2],(1,0):[2,1,0],(0,1):[0,1,2],(1,1):[0,1,0],(0,2):[0,0,2],(2,0):[2,0,0]}[a,b]
  B={3*h+j:y*z for h,y in B.items() for j,z in enumerate(c) if z}
 t=60*v*prod(w[i]for i,e in p)
 for h,y in B.items():V[h]+=y*t
D=(2*10**12)**5*2**10
def argv(q):return sum(z*3**(9-i)for i,z in enumerate(q))
assert len(set(clones))==10 and min(sum(x!=y for x,y in zip(u,v))for u,v in combinations(clones,2))==2
for q in clones:V[argv(q)]=0
assert max(V)*1000000 < 64153*D
print('all 59039 non-standard Bernstein coefficients < 0.064153')
from fractions import Fraction as Q
gap=Q('.00138')
eta=Q('1e-12')
delta=Q('.0001')
m=eta/delta
assert Q('.065536433213615')-Q('.064153')>gap
assert 2*gap/(5*Q('.2'))>=Q('.00276')
assert 6*(gap*2*delta/(Q('.2')+2*delta)-10*eta-10*m)-15*m>Q('.000007')
assert 2*(8*m+8*delta+6*eta)<Q('.00176')
print('rooted and local repair bounds checked, ordered L1 radius',eta)
radius=Q('2.35e-7')
dstar=10*radius*Q('.2')/(2*(gap-10*radius))
assert dstar < Q('.000171')
assert 2*(8*dstar+6*radius)<Q('.00276')
print('exclusion radius for global maximizers',radius)
