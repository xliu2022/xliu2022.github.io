"""Independent exact audit of Stars (3.15)-(3.17) and (3.20).

Usage: python -B Stars_audit/audit_transition.py [path/to/trans_top.json]
Only Python's standard library is used. No original checker imports.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json
import sys

S = 10**8
BS = 294*S//1000
UNITS = (7*S)**2
V = tuple(range(7))
E = tuple(combinations(V, 2))
EDGE = {(a, b): 1 << j for j, (a, b) in enumerate(E)}
EDGE.update({(b, a): z for (a, b), z in list(EDGE.items())})
STAR = [sum(EDGE[i, j] for j in V if j != i) for i in V]
LINE = lambda i, j: ((i+1) ^ (j+1))-1
FULL = {sum(EDGE[i, j] for i, j in E if k not in (i, j, LINE(i, j))) for k in V}


def check(t, *data):
    if not t:
        raise ArithmeticError(*data)


def basis_group():
    for a, b, c in product(range(1, 8), repeat=3):
        if a != b and c not in (a, b, a ^ b):
            yield tuple(x-1 for x in (a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c))


GROUP = tuple(basis_group())
STAB = tuple(p for p in GROUP if p[0] == 0)


def move(x, p):
    return sum(EDGE[p[i], p[j]] for i, j in E if x & EDGE[i, j])


def family():
    # Grow a 21-bit mask one bit at a time. At the most significant bit of
    # each forbidden star check its two earlier edges. No symmetry reduction.
    forbidden = defaultdict(list)
    for i in V:
        directions = [(j, LINE(i, j)) for j in V if j != i and j < LINE(i, j)]
        check(len(directions) == 3)
        for leaves in product(*directions):
            bits = [EDGE[i, j] for j in leaves]
            forbidden[max(bits)].append(sum(bits)-max(bits))
    check(sum(map(len, forbidden.values())) == 56)
    masks = [0]
    for t in range(21):
        bit = 1 << t
        bans = forbidden[bit]
        masks += [x+bit for x in masks if all((x & f) != f for f in bans)]
    check(len(set(masks)) == len(masks))
    check({x for x in masks if x.bit_count() >= 12} == FULL)
    return set(masks)


def decode(code):
    def pos(i, j):
        return 1 << (7*(i+1)+j+1)
    edges = [(i, j) for i, j in E if code & pos(i, j)]
    check(code == sum(pos(i, j)+pos(j, i) for i, j in edges))
    return sum(EDGE[e] for e in edges)


def table(rows, fam):
    check(len(GROUP) == len(set(GROUP)) == 168 and len(STAB) == 24)
    data = {}
    stabilizer = {}
    for row in rows:
        check(len(row) == 16 and all(type(n) is int and n >= 0 for n in row))
        code, h, *cr = row
        x = decode(code)
        c, r = cr[:7], cr[7:]
        L = (49-4*x.bit_count())*S-sum(c)
        check(x not in data and x in fam and x not in FULL)
        check(10*h >= 7*S and 20*L >= min(9*h, 13*S))
        check(all(a >= b for a,b in zip(c,r)))
        check(x.bit_count() == 11 or 100*h >= 117*S)
        check(x.bit_count() != 10 or h <= 2*S)
        orbit = set()
        for p in GROUP:
            y = move(x, p)
            orbit.add(y)
            inverse = [p.index(i) for i in V]
            values = (h, tuple(c[i] for i in inverse), tuple(r[i] for i in inverse))
            check(data.setdefault(y, values) == values, x, p)
        check(168 % len(orbit) == 0)
        stabilizer.update(dict.fromkeys(orbit, 168//len(orbit)))
    check(set(data) | FULL == fam and not set(data) & FULL)
    print("Profiles, full, bad, bad orbits:", len(fam), len(FULL), len(data), len(rows))
    return data, stabilizer


def transitions(fam, data, stabilizer):
    # Fix slot 0 by transitivity. The stabilizer acts on the graphs left on
    # the other six positions. In each such bucket use ALL unordered pairs
    # and triples with replacement. Never require a distinguished bad row.
    buckets = defaultdict(list)
    for x in fam:
        buckets[x & ~STAR[0]].append(x)
    unseen = set(buckets)
    totals = defaultdict(int)
    first_fixed = defaultdict(int)
    slack = {}

    def recount(name, choices, weight):
        # Distinguish one bad occurrence as first. Identical choices of first
        # row coincide. For each distinct first row apply inverse orbit size.
        first_fixed[name] += weight*sum(stabilizer[x] for x in set(choices))

    def record(name, value, multiplicity):
        check(value >= 0, name, value)
        totals[name] += multiplicity
        slack[name] = min(value, slack.get(name, value))

    def clique(indices, weight):
        r = [data[x][2][0] for x in indices]
        n = len(r)
        # If a maximizer is on a face, a smaller clique handles it.
        A = 4*S+sum(r)
        totals["size"+str(n)] += weight
        recount("cliques", indices, weight)
        if A > n*max(r):
            record("interior"+str(n), A*A-n*(16*S*S+sum(t*t for t in r)), weight)

    reps = 0
    while unseen:
        b = min(unseen)
        orbit = {move(b, p) for p in STAB}
        check(orbit <= unseen)
        unseen -= orbit
        weight = 7*len(orbit)
        reps += 1
        nb = {x: frozenset(j for j in V[1:] if x & EDGE[0, j]) for x in buckets[b]}
        allowed = set()
        bad = sorted(x for x in nb if x in data)
        good = sorted(x for x in nb if x in FULL)
        for x in bad:
            check(data[x][2][0] >= 0)
            hx, cx, _ = data[x]
            dx = 12-x.bit_count()
            for y in good:
                A = int(all(not (b & EDGE[e]) for e in combinations(nb[x] & nb[y], 2)))
                z = (dx-A)*S
                check(z >= S)
                record("bad-full", (z-BS)*(cx[0]-(dx+3*A)*S)-(hx-z)**2, weight)
                recount("bad-full", (x,), weight)
        for x, y in combinations_with_replacement(bad, 2):
            hx, cx, rx = data[x]
            hy, cy, ry = data[y]
            A = int(all(not (b & EDGE[e]) for e in combinations(nb[x] & nb[y], 2)))
            diff = y.bit_count()-x.bit_count()
            xx = cx[0]+2*hx-2*S*(diff+A)
            yy = cy[0]+2*hy-2*S*(-diff+A)
            zz = rx[0]+ry[0]+2*(hx+hy)-4*S*A
            check(min(xx, yy) >= 0)
            record("bad-bad", 4*xx*yy-max(0, zz)**2, weight)
            recount("bad-bad", (x, y), weight)
            if A:
                allowed.add((x, y))
                clique((x, y), weight)
        for x, y, z in combinations_with_replacement(bad, 3):
            if ((x, y) in allowed and (x, z) in allowed and (y, z) in allowed
                    and not (nb[x] & nb[y] & nb[z])):
                clique((x, y, z), weight)
    print("Six-position buckets, stabilizer orbits:", len(buckets), reps)
    print("All slots, labelled unordered multisets:", dict(sorted(totals.items())))
    print("Minimum determinant slacks in units of 1/S^2:", dict(sorted(slack.items())))
    check(all(n % 168 == 0 for n in first_fixed.values()))
    counts = {k:v//168 for k,v in first_fixed.items()}
    print("Recovered counts with the first profile fixed up to symmetry:", counts)
    check(counts == {"bad-full":10, "bad-bad":123886, "cliques":1280828})


def bound(h, L):
    # Compute exactly floor(UNITS * B_X). For u>kL rationalize the square:
    # F=(2 sqrt(u*kL)-k*a*u-kL)/(1-k*a). Handle sqrt(r)-s/t by scaling
    # inside the square root by t^2 and applying integer floor division.
    k, a, t = 36, F(3, 175), F(9, 10)
    def score(u):
        if u <= k*L:
            return (UNITS*u)//1
        scale = UNITS/(1-k*a)
        shift = scale*(k*a*u+k*L)
        d = shift.denominator
        rad = 4*scale**2*u*k*L*d*d
        return (isqrt(rad.numerator//rad.denominator)-shift.numerator)//d
    b = F(BS, S)
    u = 7*h*h/b
    v = 7*(2*t*h-t*t)/b
    exact = min(score(v), (UNITS*L/a)//1 if L >= k*a*a*u else score(u))
    # Separately reconstruct the paper's weaker rounding for the comparison
    # count. This weaker bound is not needed by the independent test above.
    precision = 10**7
    def conservative(u):
        delta = max(0, isqrt((u*precision**2)//1)+1-isqrt((k*L*precision**2)//1))
        return (precision*(u-F(delta, precision)**2/(1-k*a)))//1
    paper = min(conservative(v),
                (precision*L/a)//1 if L >= k*a*a*u else conservative(u))
    check(UNITS % precision == 0 and 0 <= (paper*UNITS)//precision <= exact)
    return exact, (paper*UNITS)//precision


def pairs(rows, data):
    # A 128-bit integer marks all subsets of the seven vertices, in order
    # of nondecreasing cardinality. Intersections give a maximum at the top bit.
    subsets = sorted(range(128), key=int.bit_count)
    sizes = [m.bit_count() for m in subsets]
    allsets = (1 << 128)-1
    avoid = [sum(1 << k for k, m in enumerate(subsets) if not m & (1 << i)) for i in V]
    triangles = [(EDGE[i,j]+EDGE[j,k]+EDGE[i,k], avoid[i] | avoid[j] | avoid[k])
                 for i,j,k in combinations(V, 3)]
    independent = [set(sum(1 << j for j in A) for A in
                       [(), *((j,) for j in V if j != i), *((j,k) for j,k in E if LINE(j,k)==i)])
                   for i in V]

    def describe(x):
        _, c, _ = data[x]
        t = [2*S*(x & STAR[i]).bit_count()+c[i] for i in V]
        vector = tuple(7*y-sum(t) for y in t)
        eligible = allsets
        for tri, selector in triangles:
            if x & tri == tri:
                eligible &= selector
        neighbors = tuple(sum(1 << j for j in V if i != j and x & EDGE[i, j]) for i in V)
        return vector, eligible, neighbors

    profiles = []
    for row in rows:
        x = decode(row[0])
        h,c,_ = data[x]
        L = 49*S-sum(c)-4*S*x.bit_count()
        v, paper = bound(F(h,S), F(L,S))
        C,T,N = describe(x)
        profiles.append((x, v, C,T,N, sum(t*t for t in C), sizes[T.bit_length()-1], paper, sorted(C)))

    coarse = expanded = comparisons = paper_comparisons = 0
    orbits = {}
    minslack = None
    paper_slack = None
    for j,(x, bx, C, tx, nx, xx, mx, px, sx) in enumerate(profiles):
        for y,by,_,_,_,yy,my,py,sy in profiles[j:]:
            # Twice C dot D <= ||C||^2 + ||D||^2, independently of labelling.
            limit = bx+by+49*UNITS
            norm_ok = xx+yy+28*min(mx,my)*UNITS <= 2*limit
            paper_limit = px+py+49*UNITS
            sorted_ok = sum(a*b for a,b in zip(sx,sy))+14*min(mx,my)*UNITS <= paper_limit
            coarse += norm_ok
            expanded += not norm_ok
            if norm_ok and sorted_ok:
                continue
            if y not in orbits:
                orbits[y] = [describe(z) for z in {move(y,p) for p in GROUP}]
            for D,ty,ny in orbits[y]:
                eligible = tx & ty
                for i in V:
                    if (nx[i] & ny[i]) not in independent[i]:
                        eligible &= avoid[i]
                alpha = sizes[eligible.bit_length()-1]
                slack = limit-sum(a*b for a,b in zip(C,D))-14*alpha*UNITS
                check(slack >= 0,x,y,slack)
                if not norm_ok:
                    comparisons += 1
                    minslack = min(slack, minslack) if minslack is not None else slack
                if not sorted_ok:
                    paper_comparisons += 1
                    gap = slack-limit+paper_limit
                    check(gap >= 0)
                    paper_slack = min(gap,paper_slack) if paper_slack is not None else gap
    print("Orbit pairs, norm bound, expanded orbits, explicit labelled checks:",
          coarse+expanded, coarse, expanded, comparisons)
    print("Minimum slack among explicit checks:", F(minslack, UNITS))
    print("Reconstructed original rounding and sorting:",paper_comparisons,F(paper_slack,UNITS))
    check(paper_comparisons == 1554 and F(paper_slack,UNITS) == F(15022006181270343,14000000000000000))


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"Stars/Flag/q2/trans_top.json"
    rows = json.loads(path.read_text(encoding="utf-8"))
    fam = family()
    data, stabilizer = table(rows, fam)
    transitions(fam, data, stabilizer)
    pairs(rows, data)
    print("PASS")
