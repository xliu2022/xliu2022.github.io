"""Independent rational verification of the matching/forest upper bounds on gains."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from itertools import combinations,product
from fractions import Fraction as Q
from collections import defaultdict
from pathlib import Path
from math import prod
import gzip,json
ROOT=Path(__file__).resolve().parents[1]
def main():
    f=json.loads(gzip.decompress((ROOT/'certificates/repair-flow.json.gz').read_bytes()));den=f['denominator'];assert den>0
    upper=tuple(map(Q,('0.35','0.18','0.18','0.35')));lower=tuple(map(Q,('0.32','0.15','0.15','0.32')))
    delta=Q(1,20);eps=Q(1,10000);kinds=[(i,j) for i in range(4) for j in range(i,4) if not(i==j and i in (1,2))]
    target={frozenset(map(int,s)) for s in ['01','03','04','12','15']}
    pairs=list(combinations(range(6),2));mult=defaultdict(Q);one=defaultdict(Q);seen=set()
    for idx,col in enumerate(product(range(4),repeat=6)):
        errors=set()
        for h,(i,j) in enumerate(pairs):
            x,y=col[i],col[j]
            if x==y and x in (1,2):continue
            if (abs(x-y)==1)!=(frozenset((i,j)) in target):errors.add(h)
        if not errors:continue
        endpoints=set(v for h in errors for v in pairs[h])
        if len(errors)==1:
            i,j=pairs[next(iter(errors))];kind=tuple(sorted((col[i],col[j])))
            one[kind]+=90*(1+(kind[0]==kind[1]))*prod(upper[col[v]] for v in set(range(6))-endpoints)
            continue
        idx=str(idx);seen.add(idx);plans=f['placements'][idx];assert sum(t[0] for t in plans)==den
        for weight,anchor,M in plans:
            assert weight>0 and anchor in M and set(M)<=errors
            verts=[v for h in M for v in pairs[h]];assert len(verts)==len(set(verts))
            reached=set(verts)
            while True:
                new=reached.union(*(set(pairs[h]) for h in errors if set(pairs[h])&reached))
                if new==reached:break
                reached=new
            assert reached==endpoints
            i,j=pairs[anchor];kind=tuple(sorted((col[i],col[j])))
            bound=Q(90*weight,den)*prod(upper[col[v]] for v in set(range(6))-endpoints)
            bound*=delta**(len(endpoints)-len(verts))*eps**(len(M)-1)
            for h in M:
                i,j=pairs[h];bound*=1+(col[i]==col[j])
            mult[kind]+=bound
    assert seen==set(f['placements'])
    # Occupancy probability is 180 prod x_i ^ s_i. Condition on the specified error.
    s=(2,1,1,2);slacks={}
    for i,j in kinds:
        coef=180*s[i]*(s[j]-(i==j))
        lowj=coef*prod(lower[v]**(s[v]-(v==i)-(v==j)) for v in range(4))
        # An incident pair (both endpoints) costs at most 2*(20/3)*delta
        # and disjoint pairs at most 48*eps. Divide by two for unordered pairs of errors.
        assert max(Q(s[k],lower[k]) for k in range(4))<=Q(20,3)
        for a,b in kinds:
            assert s[a]*(s[b]-(a==b))/(lower[a]*lower[b])<=48
        slacks[str(i)+str(j)]=(1-Q(20,3)*delta-24*eps)*lowj-one[i,j]-mult[i,j]
    assert min(slacks.values())>Q(4,25)
    return dict(placements=len(seen),max_error_degree=str(delta),error_budget=str(eps),rational_margin='4/25',per_type={k:str(v) for k,v in slacks.items()})
if __name__=='__main__':print(json.dumps(main(),indent=2))
