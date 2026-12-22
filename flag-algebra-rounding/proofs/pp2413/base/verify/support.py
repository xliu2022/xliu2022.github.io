"""Exact support at fixed order via substitution closure of the four sides."""
from itertools import permutations,product
from functools import lru_cache
from math import factorial
def frame(n):
    for k in range(n+1):
        for b in product('LR',repeat=k):
            for a in product('TB',repeat=n-k):
                L=[j for j in range(k) if b[j]=='L']
                R=[j for j in range(k) if b[j]=='R']
                T=[j+k for j in range(n-k) if a[j]=='T']
                B=[j+k for j in range(n-k) if a[j]=='B']
                x=L+list(range(k,n))+R
                y=B[::-1]+list(range(k))+T[::-1]
                yield tuple(y.index(j)for j in x)
@lru_cache(None)
def supp(n):
    d=set(frame(n))
    for i in range(2,n):
        for p in supp(n+1-i):
            for j,a in enumerate(p):
                L=tuple(x+(i-1)*(x>a) for x in p)
                for q in supp(i):
                    d.add(L[:j]+tuple(a+x for x in q)+L[j+1:])
    return d
def drop(p,j):
    return tuple(x-(x>p[j]) for x in p if x!=p[j])
def basis(n):
    yield from (p for p in permutations(range(n)) if p not in supp(n) and all(drop(p,j) in supp(n-1) for j in range(n)))
if __name__=='__main__':
    import sys
    if not __debug__: raise RuntimeError('no -O')
    for n in range(4,11 if '--full' in sys.argv else 9):
        B=list(basis(n))
        assert len(supp(n))==[24,118,656,3882,23720,147854,936128][n-4]
        assert len(B)==[0,2,12,0,0,0,0][n-4]
        print(n,len(supp(n)),factorial(n)-len(supp(n)),len(B),[''.join(str(i+1)for i in p) for p in B[:16]])
