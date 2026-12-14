"""Rational verification of local gains, landmark mass bounds, and absorption thresholds."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, isqrt
from pathlib import Path
from prepare import template

L = F(345600, 7174453)
Q13 = F(91923366371331253424137848318546875, 973597509383624113671779157308424799125504)
XI = F(7, 50000)
U = F(1, 27)
KEPT = {433, 528, 532, 596, 604, 1536, 7202, 9728, 9736, 9800}
B = template()
F_EDGES = [(0, 1), (0, 2), (1, 3), (2, 3), (0, 4), (1, 5)]
PAIR = list(combinations(range(6), 2))
F_MASKS = {frozenset(tuple(sorted((p[i], p[j]))) for i, j in F_EDGES) for p in permutations(range(6))}


def rooted_shapes():
    # Partition each F-root deletion into possible core cells. Different cells must be homogeneous.
    adj = [[tuple(sorted((i, j))) in F_EDGES for j in range(6)] for i in range(6)]
    def partitions(xs, blocks=()):
        if not xs:
            yield blocks
            return
        a, *rest = xs
        for k in range(len(blocks)):
            yield from partitions(rest, blocks[:k]+(blocks[k]+(a,),)+blocks[k+1:])
        yield from partitions(rest, blocks+((a,),))
    shapes = set()
    for root in range(6):
        for blocks in partitions([v for v in range(6) if v != root]):
            if any(len({adj[x][y] for x in u for y in v}) != 1 for u, v in combinations(blocks, 2)):
                continue
            shape = tuple(sorted(map(len, blocks), reverse=True))
            shapes.add(shape)
            if shape[0] == 2:
                u, v = next(g for g in blocks if len(g) == 2)
                assert not adj[u][v] and adj[root][u] != adj[root][v]
            if shape == (4, 1):
                big = next(g for g in blocks if len(g) == 4)
                v, = next(g for g in blocks if len(g) == 1)
                assert adj[root][v] and sum(adj[root][u] for u in big) == 2
                assert all(not adj[u][v] for u in big)
    assert shapes == {(1, 1, 1, 1, 1), (2, 1, 1, 1), (4, 1), (5,)}
    return [list(shape) for shape in sorted(shapes)]


def mass_differences():
    # Square-free pieces of the five-satellite polynomials for three standard types.
    tabs = {i: [Counter() for _ in range(6)] for i in [0, 6, 7]}
    hits = set()
    for s in combinations(range(27), 6):
        if frozenset((i, j) for i, j in PAIR if B[s[i]][s[j]]) not in F_MASKS:
            continue
        hits.add(s)
        for i in set(s).intersection(tabs):
            remaining = tuple(j for j in s if i != j)
            for k in range(6):
                tabs[i][k].update(combinations(remaining, k))
    assert len(hits)==25920 and 720*F(len(hits), 27**6-27)==L
    assert all(t[0][()] == 5760 for t in tabs.values())
    diffs = []
    for j in (6, 7):
        diffs.append([(tabs[0][k]-tabs[j][k]).total()+(tabs[j][k]-tabs[0][k]).total() for k in range(1,6)])
    # Check transitivity on ordered pairs from the independently checked input generators.
    return diffs, hits


def code_distance_and_orbits(generators):
    for j, count, sep in [(6, 27*16, 10), (7, 27*10, 16)]:
        pairs = {(0,j)}
        todo = list(pairs)
        for x,y in todo:
            for g in generators:
                z = (g[x],g[y])
                if z not in pairs:
                    pairs.add(z)
                    todo.append(z)
        assert len(pairs) == count
        for x,y in pairs:
            assert sum(B[x][k] != B[y][k] for k in range(27) if k not in (x,y)) == sep


def root_gains(rows, diffs):
    scale = 16*4096**2
    good = [r for r in rows if r[2]]
    out = []
    for r in (F(0), F(27,1000), F(1,20), F(15,1000)):
        factor = (1+r)**5-1-5*r
        value, mask = min(((g-r*norm-factor*ab)*1024 / (scale*h), s)
                          for s, _, h, g, norm, ab, _, _ in good)
        alpha = value * F(120,27**4)/(1+r)
        same_cell = 5*((1+r)/27)**4
        standard = max(sum(v*r**k for k,v in enumerate(row,1))/sep
                       for row,sep in zip(diffs,(5,8)))
        nearest = alpha-same_cell-standard*F(120,27**4)/(1-r)
        out.append(dict(r=str(r), limiting_mask=mask, adaptive=str(alpha-same_cell), nearest=str(nearest)))
    assert F(out[0]['nearest'])>F(1133,100000)
    assert F(out[1]['nearest'])>F(522,100000)
    assert F(out[2]['adaptive'])>F(555,100000)
    assert F(out[3]['adaptive'])>F(1037,100000)
    return out


def upper_sqrt(v, den=10**8):
    k = isqrt(v.numerator*den**2//v.denominator)
    ans = F(k,den)
    return ans if ans*ans == v else ans+F(1,den)


def exp_lower(t):
    return sum((-t)**k / factorial(k) for k in range(6))


def landmarks(data, full):
    assert len(data)==32768 and len(full)==5486
    # A common lower bound works for every retained witness family with at least 80 subsets.
    pg = F(39794,44897)
    generic = pg*80*F(317,10000)**5
    groups = {}
    for word, dist, _, _, m, max_inc, sq in data:
        if dist and m<80:
            groups.setdefault((m,max_inc,sq),[]).append(word)
    floors={}
    # Use exact Taylor bounds for log and exp. Bin endpoints enclose the entire range of s.
    segments=128
    for m,top,sq in groups:
        norm=upper_sqrt(F(sq,m*m)-F(25,21))
        bounds=[]
        for k in range(segments):
            slo=XI*k/segments
            radius=27*upper_sqrt(XI*(k+1)/segments)
            p=1-(XI-slo)/(U-radius/27)**2
            t=radius*norm+F(top,2*m)*radius**2/(1-radius)**2
            bounds.append(p*m*U**5*exp_lower(t))
        floors[m,top,sq]=min(bounds)
    def bound(accept):
        low=generic
        for sig, ws in groups.items():
            if any(accept(word) for word in ws):
                low=min(low,floors[sig])
        return Q13/(360*low)
    far={w for w,d,*_ in data if d>=2}
    bad={w for w,d,*_ in data if d and w not in KEPT}
    assert len(bad)==32714 and far<=bad
    b=bound(bad.__contains__)
    bfar=bound(far.__contains__)
    assert b<F(248,10**6) and bfar<F(134,10**6)
    table=lambda x: {str(d):[min(t[3] for t in x if t[1]>=d),min(t[4] for t in x if t[1]>=d)]
                     for d in range(1,max(t[1] for t in x)+1)}
    a27 = Q13/(360*F(1,40)*F(35,1000)**5*960)
    assert a27<F(21,100000)
    return dict(fifteen=table(data), full27=table(full), retained_codes=32768-len(bad),
                exceptional_mass=str(b),far_only_mass=str(bfar),conditional_27_mass=str(a27))


def core_constants():
    out=[]
    for r,h in [(F(0),F(29,10000)),(F(27,1000),F(237,100000)),(F(1,20),F(192,100000)),(F(27,200),F(3,8000)),(F(15,1000),F(225,100000))]:
        g1=(5376-22560*r-29160*r**2-144384*r**3-49920*r**4)/27**4
        g2=(12478-25544*r-29700*r**2-122888*r**3-39362*r**4)/27**4
        A=F(222934,137781)*(1+r)**3
        Bc=F(7178,1215)*(1+r)**2
        c=15*(min(g1,g2)-(A+Bc/4)*h)
        assert c>F(16,1000)
        out.append(dict(r=str(r),max_core_error_degree=str(h),c=str(c)))
    b=F(1,4000);a=1-b
    thresholds=[15*(a**-4-1),5*(a**-4-1)]
    assert thresholds[0]<F(16,1000) and thresholds[1]<F(51,10000)
    assert F(1,540)+b<F(1,200) and 2*b<F(9,4000)
    # A subset discarded from an extremizer costs only quadratically after renormalising.
    loss=1-(1-6*b)/a**6
    return dict(cases=out,absorption_thresholds=list(map(str,thresholds)),relative_core_density_loss=str(loss))


def obstruction(hits):
    # Put each double cell's whole weight on one end and make each surviving class independent.
    pairs=((0,24),(1,4),(2,5),(6,17),(9,11),(19,20))
    singles=set(range(27))-{i for p in pairs for i in p}
    best=(0,0)
    from math import prod
    for selection in range(64):
        weights=[int(i in singles) for i in range(27)]
        for j,p in enumerate(pairs):weights[p[(selection>>j)&1]]=2
        best=max(best,(sum(prod(weights[i] for i in s) for s in hits),selection))
    value=F(720*best[0],27**6)
    assert value<L
    return dict(best_of_64=str(value),mask=best[1],unrestricted_lower=str(L))

def full_marker_bridge(lookup):
    counts=[]
    for x,y in [(0,7),(0,6)]:
        result=0
        for t in combinations([v for v in range(27) if v not in (x,y)],4):
            six=(x,y)+t
            g=sum(B[six[i]][six[j]]<<(j*(j-1)//2+i) for i,j in PAIR)
            assert lookup[g]==0
            result+=bool(lookup[g^1]&2)
        counts.append(result)
    assert counts==[1296,2240]
    b=F(1,4000); h=F(237,100000)
    tail=Q13/(360*min(counts)*F(36,1000)**4*F(1,2)*h*(1-b))
    assert tail+F(145,10**6)<b and F(74,100000)+b/(1-b)<F(1,1000)
    return dict(all_13_pair_flip_counts=counts,extra_mass_after_honest_vertices=str(tail))


def external_vertices(bad_mass, detector_degrees):
    degree=[sum(v in edge for edge in F_EDGES) for v in range(6)]
    for v in range(6):
        assert any(degree[u]==3 and tuple(sorted((u,v))) in F_EDGES for u in range(6))
        assert any(u!=v and degree[u]==1 and tuple(sorted((u,v))) not in F_EDGES for u in range(6))
    # One extremal-root comparison for exact constant rows in the fifteen bits.
    pg=F(39794,44897)
    max_roles=max(F(3,8)*d.count(1)/50+F(27,64)*d.count(4)/234 for d in detector_degrees)
    expected_v=max_roles*Q13/(720*F(31,1000)**4*pg)
    cutoff=F(95,1000)
    k=112
    bounds=[]
    for i in range(256):
        slo=XI*i/256
        shi=XI*(i+1)/256
        m=U-upper_sqrt(shi)
        p=1-(XI-slo)/m**2
        t_bound=2*(XI-slo)/(m*p)
        v_bound=max_roles*Q13/(720*p*(U-upper_sqrt(shi/4))**4)
        assert t_bound<cutoff
        bounds.append((F(bad_mass)+k*v_bound)/(1-t_bound/cutoff))
    z=max(bounds)
    assert z<F(513,10**6)
    assert k*(L-5*z-5*cutoff**4)>5+F(320,3)*z
    b=F(513,10**6)
    thresholds=[15*((1-b)**-4-1),5*((1-b)**-4-1)]
    last=core_constants()['cases'][-1]
    assert F(last['c'])>thresholds[0] and F(1037,100000)>thresholds[1]
    assert F(1,1800)+b<F(1,200) and 2*b<F(9,4000)
    core_deficit=L*(1-(1-6*b)/(1-b)**6)
    assert core_deficit<F(191,10**9)
    return dict(witness_role_bound=str(max_roles),expected_weighted_external_error=str(expected_v),
                induced_density_deficit_from_L=str(core_deficit),
                thresholds_ordinary_core=list(map(str,thresholds)),
                cutoff=str(cutoff),multiplier=k,ordinary_label_exception_mass=str(z))
