"""Independent finite sanity checks. The all-order proof is analytic."""
from itertools import combinations as C
from fractions import Fraction as Q
L=Q(38400,637421)
V=[set(p)for p in C(range(8),2)]
def adjacent(i,j):return bool(V[i]&V[j])and i!=j
counts={}
for i,j in C(range(28),2):
    s={i,j}
    n=0
    while len(s)>n:
        n=len(s)
        s.update({k for k in range(28)if k not in s and len({adjacent(h,k)for h in s})==2})
    assert len(s)==28
    n=sum(adjacent(i,k)!=adjacent(j,k)for k in range(28)if i!=k!=j)
    assert n==(10 if adjacent(i,j) else 16)
    counts[n]=counts.get(n,0)+1
assert counts=={10:168,16:210}
assert L==Q(40320*720,28**6-28)
N=0;n=1
for k in range(1,51):
    N=28*N+40320*n**6;n*=28
    assert N==L*(n**6-n)/720
print('The closure of every pair is the full template. Checked the first 50 finite recurrences.')
