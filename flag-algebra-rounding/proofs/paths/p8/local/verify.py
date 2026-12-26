"""Exhaustive check for double-switch.md, using only Python's standard library."""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
if not __debug__:
    raise RuntimeError("Run without -O")
J=range(9)
def bitset(it):
    return sum(1<<(i%9) for i in it)
def roles(i):
    return bitset([i-1,i+1])
def can(v):
    return min(bitset([i+d*j for j in J if (v>>j)&1]) for i in J for d in [-1,1])
def dist(i,j):
    return min((i-j)%9,(j-i)%9)
leg={roles(i)|(b<<i):i for i in J for b in range(2)}
assert len(leg)==18
assert set(map(can,leg))=={5,7}
assert min((a^b).bit_count() for a in leg for b in leg if leg[a]!=leg[b])==2
want={1:(1,21,4),3:(1,15,3),15:(2,3,3),21:(3,1,4)}
cnt=Counter()
pairs={w:set() for w in want}
single={}
for v in range(512):
    if v in leg:
        continue
    w=can(v)
    fix=[(j,leg[v^(1<<j)]) for j in J if v^(1<<j) in leg]
    if not fix:
        continue
    cnt[w]+=1
    if w not in want:
        assert len(fix)==1
        single[w]=dist(*fix[0])
        assert single[w]=={11:2,23:3,37:4,39:4}[w]
        continue
    assert len(fix)==2
    (j,i),(l,h)=fix
    d,dual,D=want[w]
    assert i!=h and dist(j,i)==dist(l,h)==d and dist(j,l)==D
    assert (j,l) not in pairs[w]
    pairs[w].add((j,l))
    f=(1<<j)|(1<<l)
    assert can(v^f)==dual
    assert {k for k in J if ((v^f)^(1<<k)) in leg}=={j,l}
    assert len({u&~f for u in [v,roles(j),roles(l)]})==3
assert single=={11:2,23:3,37:4,39:4}
for w,(_,_,D) in want.items():
    assert pairs[w]=={(i,j) for i,j in combinations(J,2) if dist(i,j)==D}
print('512 words. Nonempty repair orbits and orbit sizes',sorted(cnt.items()))
print('Exchange pairs, disjoint 7-bit patterns and flip distances all checked.')
assert (Q(11)+2*Q(91,1000))**2>125
assert Q(21,10)/8==Q(21,80)
# Verify final identity for all k,t by unisolvence, both degrees at most two.
for k in [0,1,2]:
    for t in [0,1,2]:
        assert k*k*(2-t)**2-8*(2-k)*t*(k-t)==((4-k)*t-2*k)**2
print('Constant and polynomial checks passed.')
def prices(a,b):
    def g(x):
        return Q(21,80)*(2-x)**2/x
    assert 1<=a<=2 and 1<=b<=2
    return {1:a,3:b,11:Q(1),15:b,21:a+2*g(b),23:1+g(b),37:1+g(a),39:1+g(a)}
assert prices(Q(1),Q(5,4))=={
    1:1,3:Q(5,4),11:1,15:Q(5,4),21:Q(989,800),23:Q(1789,1600),37:Q(101,80),39:Q(101,80)}
W=prices(Q('1.01518'),Q('1.2508'))
assert max(W.values())/2==Q('0.6254')
print('Paired weights verified. Uniform choice', {w:str(v) for w,v in W.items()})
# Check (3) and combination of the two estimates in (1).
h=Q(21,10)
e=Q(1,5)
a=1+e
assert h/3==Q(7,10) and h*Q(2,21)==e
y=Q(73,100)
f=20*y**3+210*y**2-336*y+126
g=60*y**2+420*y-336
assert [f+g*(x-y) for x in [Q(3,5),Q(1)]]==[Q(467,6250),Q(3451,3125)]
# Each row means a dot product with the vector of L_w, bounded by the
# corresponding dot product with the vector of Z_w.
rows=[
    (1-e, {1:1,21:1,37:Q(7,10),39:Q(7,10)}, {1:1,21:1,37:Q(7,10),39:Q(7,10)}),
    (Q(1), {3:1,15:1,21:e,23:e}, {3:a,15:a,21:2*e,23:e}),
    (e, {1:1}, {1:2}),
    (Q(1), {11:1}, {11:1}),
    (1-e, {23:1}, {23:1}),
    (1-(1-e)*Q(7,10), {37:1,39:1}, {37:1,39:1}),
]
for w in cnt:
    assert sum(z*l.get(w,0) for z,l,r in rows)==1
    assert sum(z*r.get(w,0) for z,l,r in rows)==(a if w in want else 1)
print('Combined bound checked. 2 E Vtilde <= 6/5 E z.')
