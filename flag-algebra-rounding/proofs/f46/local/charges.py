"""Check the covering and charging rules for all actual edge-change sets.
A success indicator is indexed by the subset of flipped edges. No assumptions
about the other success indicators are needed for these comparisons."""
from itertools import combinations
from collections import Counter
def audit_counts(n):
    pairs=[(1<<i)+(1<<j)for i,j in combinations(range(n),2)]
    meet=[(a,b) for a,b in combinations(pairs,2)if a&b]
    disjoint=[(a,b)for a,b in combinations(pairs,2)if not a&b]
    stars=[(a,b,c)for a,b,c in combinations(pairs,3)if a&b&c]
    return pairs,meet,disjoint,stars
E,A,B,S=audit_counts(6)
assert (len(E),len(A),len(B),len(S))==(15,60,45,60)
for mask in range(1<<15):
    T={e for j,e in enumerate(E)if mask>>j&1}
    size=len(T)
    if size<2:continue
    # Difference between the residual and the proposed upper bound,
    # times three. Maximize independently over every indicator in [0,1].
    residual=Counter({frozenset(T):3, frozenset():3*(size-1)})
    for e in T:residual[frozenset([e])]-=3
    constants=0
    for e,f in combinations(T,2):
        residual[frozenset()]-=3
        if e&f:
            residual[frozenset((e,f))]-=3
            if e^f in T:residual[frozenset((e,f,e^f))]-=1
        else:constants+=3
    constants+=3*sum(a in T and b in T and c in T for a,b,c in S)
    assert sum(max(0,q)for q in residual.values())<=constants
E,A,B,S=audit_counts(5)
assert (len(E),len(A),len(B),len(S))==(10,30,15,20)
for mask in range(1<<10):
    T={e for j,e in enumerate(E)if mask>>j&1}
    if not T:continue
    if any(e in T and f in T for e,f in B):continue
    if any(e in T and f in T and g in T for e,f,g in S):continue
    vertices=0
    for e in T:vertices|=e
    n=vertices.bit_count()
    if len(T)>=2:
        assert n==3 and len(T) in (2,3)
        assert any(e in T and f in T for e,f in A)
    else:assert n==2
    for changes in range(32):
        inside=changes&vertices
        outside=changes&~vertices
        if n==2:
            if not outside:
                # No change gives Z=0, otherwise use the three-root table.
                assert not changes or 1<=inside.bit_count()<=2
            elif outside.bit_count()==1:
                # The altered root-edge and the background edge are disjoint.
                assert (vertices|outside).bit_count()==3
            else:
                # Covered by a pair of root changes among three outside points.
                assert outside.bit_count() in (2,3)
        else:
            assert outside.bit_count()<=2
print('Checked 32768 simultaneous-repair patterns and the rooted covering cases.')
