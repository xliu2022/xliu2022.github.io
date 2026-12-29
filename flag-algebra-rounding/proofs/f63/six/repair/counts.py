from pre import *
from itertools import permutations
from functools import lru_cache
target={tuple(int((min(i,j),max(i,j)) in F) for i,j in combinations(p,2))for p in permutations(range(6))}
assert len(target)==360
L=list(product(range(10),repeat=3))
perms=[(0,*p)for p in permutations(range(1,5))]
def reps(v):
 return min(tuple(p[a%5]+5*(a//5)for a in v)for p in perms)
def eval0(p,f=False,two=False):
    poly=Counter()
    for t in L:
        if two and 5 in t:continue
        z=p+t
        s=tuple(int(adj(z[i],z[j])) ^ int(i==0 and f and z[j]==5) for i,j in combinations(range(6),2))
        val=int(s in target)
        if two:val+=int((1-s[0],1-s[1])+s[2:] in target)
        if val:poly[tuple(sorted(t))]+=val
    return taylor(poly,3,two)
def triples(r,R):
 A=max((test(eval0(p,f),r),p,f)for p in {reps(p)for p in product(ix,range(10),range(10))}for f in (0,1))
 B=max((test(eval0(p,False,True),R),p)for p in {reps(p)for p in product(ix,repeat=3)})
 print('Triple bounds',float(A[0]),A[1:],float(B[0]),B[1:])
 return A[0],B[0]
if __name__=='__main__':print(triples(Q('.019'),Q('.023')))
