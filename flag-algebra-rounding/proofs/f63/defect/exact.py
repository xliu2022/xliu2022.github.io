"""Independent check of the reduced value formula; no numerical root selection."""
from itertools import permutations
from collections import Counter
from fractions import Fraction as Rat
from sympy import symbols, Poly
if not __debug__: raise RuntimeError('Assertions required')
t=symbols("t")
f=Poly(6*t**7-18*t**6+14*t**5+47*t**4-150*t**3+184*t**2-126*t+39,t)
assert f.count_roots(Rat('1.50826'),Rat('1.50827'))==1
edges={(0,1),(0,2),(0,3),(0,5),(1,2),(1,3),(4,5)}
ad=lambda i,j:(i//5==j//5)^(i%5==j%5)
assert sum(all((tuple(sorted((r[i],r[j]))) in edges)==((i,j)in edges) for j in range(6)for i in range(j))for r in permutations(range(6)))==2
# Directly embed F, with repeated labels allowed and the bottom left empty.
def rec(w):
 if len(w)==6:
    yield (sum(i in (1,2,3,4) for i in w),sum(i>=6 for i in w),w.count(0))
    return
 for i in [0,1,2,3,4,6,7,8,9]:
    if all(ad(i,k)==((j,len(w))in edges)for j,k in enumerate(w)):yield from rec(w+[i])
z=Counter(rec([]))
assert z==Counter({x:24 for x in [(4,2,0),(3,2,1),(2,4,0),(2,2,2),(1,4,1)]})
a,b,c=symbols('a b c')
p=360*sum(v*a**i*b**j*c**k for (i,j,k),v in z.items())
assert (p-8640*a*b**2*(a**3+a*a*c+a*b*b+a*c*c+b*b*c)).expand()==0
print("Reduced exact formula PASS", z)
from itertools import combinations
def contains(n,edges,w=()):
    if len(w)==n:return True
    return any(contains(n,edges,w+(i,)) for i in range(10)
               if all(ad(i,k)==((j,len(w)) in edges) for j,k in enumerate(w)))
assert not contains(5,{(0,1),(0,2),(1,2),(0,3)})
assert not contains(5,set(combinations(range(5),2))-{(2,4),(3,4)})
assert not contains(6,{(i,j) for i,j in combinations(range(6),2) if i//3==j//3})
print("No A, B, D in the full 10-cell template PASS")
