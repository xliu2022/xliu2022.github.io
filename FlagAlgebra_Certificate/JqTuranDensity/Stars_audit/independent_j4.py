"""Direct rational checks of the seven-position J4 score and variance bound.

Run from the extracted directory with python -B Stars_audit/independent_j4.py.
An optional argument is the path to frames.json. No verifier imports or caches
from the paper. The score check covers five examples. The separate Bernstein
calculation covers the whole rectangle for (3.10) and (3.11).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json
import sys

D = 10**16
M = 10**12
R = tuple(range(7))


def rank(i, j, k):
    a, b, c = sorted((i, j, k))
    return comb(c, 3) + comb(b, 2) + a


def ceil(r):
    return -(-r // 1)


def check(truth):
    if not truth:
        raise ValueError("J4 score mismatch")


def variance():
    # Feasibility of (3.10),(3.11) requires both polynomials >= 0.
    # The first is RHS minus LHS of (3.10) with m^2 absorbed into D*(2/3-D*).
    # The second is the RHS of (3.11) times u^2 s^2. Degrees <= 4 in each input.
    @lru_cache(None)
    def polynomials(x, y):
        beta = F(293, 1000)
        m, s, u, V = 1+x, 2+x-y, (1+x)*(1-y), x*y
        first = (m/2+beta*x)*(m/6-beta*x)*y*s*s - beta**2*x*((3+x)/2-y)**2
        second = (u*u/28 + F(431, 1000)*beta*V*u - beta**2*(V*V+2*V))*s*s
        second -= beta**2*(u/2 + 1+V)**2
        return first, second

    # Matrix K sends values at 0,1/4,1/2,3/4,1 to 36 times the quartic
    # Bernstein coefficients. Verify this by multiplying with the basis matrix.
    K = ((36, 0, 0, 0, 0), (-39, 144, -108, 48, -9),
         (26, -128, 240, -128, 26), (-9, 48, -108, 144, -39), (0, 0, 0, 0, 36))
    grid = range(5)
    for i in grid:
        for j in grid:
            product = sum(K[i][r]*comb(4, j)*(4-r)**(4-j)*r**j for r in grid)
            check(product == 36*256*(i == j))

    def transform(rows):
        return [[sum(a*b for a, b in zip(row, k)) for row in rows] for k in K]

    todo = [(F(0), F(133, 100), F(0), F(64, 100), 0)]
    count = [0, 0]
    splits, depth = 0, 0
    while todo:
        a, b, c, d, level = todo.pop()
        depth = max(depth, level)
        samples = [[polynomials(a+i*(b-a)/4, c+j*(d-c)/4) for j in grid] for i in grid]
        for k in (0, 1):
            values = [[xy[k] for xy in row] for row in samples]
            # K * values * K^T, with a positive common scaling of 36^2.
            if max(max(row) for row in transform(transform(values))) < 0:
                count[k] += 1
                break
        else:
            check(level < 14)
            splits += 1
            x, y = (a+b)/2, (c+d)/2
            todo.extend((l, h, q, r, level+1)
                        for l, h in [(a, x), (x, b)] for q, r in [(c, y), (y, d)])
    check(sum(count) == 3*splits+1)
    print("Variance rectangle, leaves excluded by (3.10) and (3.11)", count,
          "four-way splits", splits, "maximum depth", depth)


def audit(path):
    flags = json.loads(path.read_text(encoding="utf8"))
    check((flags["num"], flags["den"], flags["scale"]) == (1, 2, 10**8))
    check(flags["bonus"] == [15_000_000_000, 106_800_000_000])
    check(all(r[3] == 0 for r in flags["filter"]))
    reg = dict(zip((0, 1, 3, 7, 8, 9, 11, 15), flags["reg4"]))
    p = F(1, 2)

    @lru_cache(None)
    def gram(key, r, x, y):
        # Evaluate a single matrix entry from the supplied columns.
        rows = flags[key]
        if key in ("five", "joint"):
            _, ids, rows = next(t for t in rows if t[0] == r)
            x, y = ids.index(x), ids.index(y)
        elif key != "pair":
            rows = rows[r]
        return F(sum(row[x] * row[y] for row in rows), D)

    def sample(mask):
        def edge(i, j, k):
            return (mask >> rank(i, j, k)) & 1

        def code(A, x):
            return sum(edge(A[i], A[j], x) << (comb(j, 2) + i)
                       for i, j in combinations(range(len(A)), 2))

        def roots(A):
            return sum(edge(A[i], A[j], A[k]) << rank(i, j, k)
                       for i, j, k in combinations(range(len(A)), 3))

        def pair(a, b, x, y):
            return edge(a, b, x) + edge(a, b, y) + 3*edge(a, x, y) + 6*edge(b, x, y)

        def six(a, b, c, d, x, y):
            A = (a, b, c, d)
            r, e = roots(A), edge(a, b, c)
            u, v = code(A, x), code(A, y)
            X = edge(a, x, y)
            s = e - p + F(reg.get(r, 0), D)*(X - p)
            s += gram("pair", 0, pair(a, b, c, d), pair(a, b, x, y))
            if r + 1 == 2**r.bit_count():
                s += gram("four", r.bit_count(), u, v)
            h = code(A[:3], d)
            if h in (0, 1, 3, 7) and h == code(A[:3], x) == code(A[:3], y):
                j = 4*e + (0, 1, 3, 7).index(h)
                s += (p - edge(d, x, y))*F(flags["cells"][j], D)
            for r0, key, weights, coeff in flags["cuts"]:
                if r != r0:
                    continue
                if key == "all":
                    factor = F(2, 3) - X
                    i1, i2 = u, v
                else:
                    kind, i = key
                    j = A[i]
                    if not edge(a, j, x) or not edge(a, j, y):
                        continue
                    sub = [z for z in range(64) if (z >> comb(i, 2)) & 1]
                    i1, i2 = sub.index(u), sub.index(v)
                    factor = p - X if kind == "n" else (1-X)*(1-edge(j, x, y)) - p*X
                s += factor * F(weights[i1]*weights[i2]*coeff, 10_000*D)
            return M * s

        def probe(a, b, c, x, y):
            def k(z):
                return edge(b, c, z) + 2*edge(a, c, z) + 4*edge(a, b, z)
            h, j = sorted((k(x), k(y)))
            return h + comb(j+1, 2) + 36*(edge(a, x, y) + 2*edge(b, x, y) + 4*edge(c, x, y))

        raw, Z, full = F(0), 0, 0
        for A in combinations(R, 6):
            full += roots(A).bit_count() == 16
            samples = [six(*perm) for perm in permutations(A)]
            raw += F(15, 720)*sum(samples)
            Z += 15*ceil(F(sum(ceil(z) for z in samples), 720))

        for A in combinations(R, 3):
            a, x, y, z = sorted(set(R)-set(A))
            for b, c, d in [(x, y, z), (y, x, z), (z, x, y)]:
                q = F(M, 6)*sum(gram("seven", edge(*A), probe(*perm, a, b), probe(*perm, c, d))
                                  for perm in permutations(A))
                Z += ceil(q)
                raw += q

        for A in combinations(R, 5):
            x, y = sorted(set(R)-set(A))
            labs = [(roots(perm), code(perm, x), code(perm, y)) for perm in permutations(A)]
            t = min(w[0] for w in labs)
            J = [(u, v) for m, u, v in labs if m == t]
            q = M * gram("five", t, min(h[0] for h in J), min(h[1] for h in J))
            j = F(M, len(J))*sum(gram("joint", t, u, v) for u, v in J)
            Z += 5*(ceil(q)+ceil(j))
            raw += 5*(q+j)
            terms = [F(M*r, D)*(edge(i, x, y)-p) for r, i in zip(flags["reg5"][roots(A)], A)]
            raw += sum(terms)
            Z += sum(ceil(r) for r in terms)

        for A in combinations(R, 4):
            B = tuple(set(R)-set(A))
            k = roots(A).bit_count()
            labs = [perm for perm in permutations(A) if roots(perm) == 2**k - 1]
            terms = [coeff*(p-edge(*B)) for j, T, coeff, _ in flags["filter"]
                     if j == k for perm in labs if all(code(perm, x) in T for x in B)]
            raw += F(3, len(labs))*sum(terms)
            Z += 3*ceil(F(sum(ceil(r) for r in terms), len(labs)))

        bonus = 15*full*flags["bonus"][0] - 105*(full == 7)*flags["bonus"][1]
        print("mask", mask, "edges", mask.bit_count(), "n16", full, "105M*Score", raw,
              "Z+", Z+bonus, "rounding difference", Z-raw)
        check(raw <= Z and Z+bonus < 0)
        if mask == 0:
            check(raw == F(-156278603817, 4000) and Z == -39_069_450)

    fano = sum(1 << rank(i, j, k) for i, j, k in combinations(R, 3) if (i+1) ^ (j+1) ^ (k+1))
    for mask in (0, fano, fano & ((1 << 20)-1), fano & (fano-1), fano & 21_346_085_600):
        sample(mask)


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "Stars/Flag/q2/frames.json"
    variance()
    audit(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
