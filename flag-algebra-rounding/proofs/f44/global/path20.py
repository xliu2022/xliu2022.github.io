"""Check the 20-position construction by a subset count and an ordered walk count."""
from itertools import combinations,permutations
from fractions import Fraction as Q
from collections import Counter
if not __debug__:raise RuntimeError('Enable assertions')
def adjacent(a,b):
    if a>=18 and b>=18:return False
    a,b=sorted((a,b))
    if b>=18:return a//9==b-18
    if a==b:return False
    x,y=a%9,b%9
    return ((x//3==y//3) or (x%3==y%3))==(a//9==b//9)
n=20
V=range(n)
adj=[{b for b in V if adjacent(a,b)} for a in V]
def path(s):
    d=sorted(len(adj[x].intersection(s)) for x in s)
    if d!=[1,1,2,2,2]:return False
    seen={s[0]}
    for i in range(4):seen.update(set.union(*(adj[x] for x in seen)).intersection(s))
    return len(seen)==5

def check():
    from math import comb
    assert all(len(s)==9 for s in adj)
    C=Counter(tuple(i for i in s if i>=18) for s in combinations(V,5) if path(s))
    assert C=={():1476,(18,):414,(19,):414,(18,19):216}
    print('subset count',C)
    # Second construction of the matrix, via an antipodal double cover on ten positions.
    def lift(z):return (z%9,z//9) if z<18 else (9,z-18)
    def edge(x,y):
        i,b=lift(x);j,c=lift(y)
        if i==j:return False
        return (b^c)==int(max(i,j)<9 and i//3!=j//3 and i%3!=j%3)
    assert all(edge(x,y)==adjacent(x,y) for x in V for y in V)
    ordered=sum(all(edge(s[i],s[j])==(j==i+1) for i,j in combinations(range(5),2)) for s in permutations(V,5))
    assert ordered==5040==2*sum(C.values())
    print('ordered paths',ordered)
    density=Q(60*ordered,n**5-n)
    assert density>Q(1968,20995)
    print('exact lower',density,float(density),'improvement',float(density-Q(1968,20995)))
    print('nonrecursive lower',Q(60*ordered,n**5))
    return density
if __name__=='__main__':check()
