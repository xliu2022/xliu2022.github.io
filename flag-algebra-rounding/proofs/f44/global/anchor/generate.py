"""graph6 input for the original F44, apply the anchor in the complement."""
import sys
from pathlib import Path
from itertools import combinations,permutations
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from path20 import adjacent
R=(0,1,15,5,3)
T={}
for i in range(20):
    mask=sum(int(adjacent(i,v))<<j for j,v in enumerate(R))
    T[mask]=i
    if i in R:T[mask|1<<R.index(i)]=i
assert len(T)==25 and not {0,31}&set(T)
for order in [tuple((i+t*j)%5 for j in range(5))for i in range(5)for t in (-1,1)]:
    D={T[m]:T[sum(((m>>k)&1)<<j for j,k in enumerate(order))]for m in T}
    assert len(set(D.values()))==20
    assert all(T[sum(((m>>k)&1)<<j for j,k in enumerate(order))]==D[T[m]] for m in T)
    assert all(adjacent(i,j)==adjacent(D[i],D[j]) for i,j in combinations(range(20),2))
