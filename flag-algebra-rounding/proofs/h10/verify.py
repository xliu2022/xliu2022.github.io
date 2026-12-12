"""Exact checker for the H10 certificate. Requires only the Python standard library."""
import argparse
import gzip
from itertools import permutations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
H10 = ("123", "124", "134", "125", "135", "245", "236", "246", "346", "456")
TRIPLES = tuple((a, b, c) for c in range(6) for b in range(c) for a in range(b))
INDEX = {e: i for i, e in enumerate(TRIPLES)}
EDGES = tuple(tuple(int(i) - 1 for i in e) for e in H10)
IDENTIFIED = {tuple(sorted(0 if v == 5 else v for v in e)) for e in EDGES}


def require(test, message):
    if not test:
        raise ValueError(message)


def positive_definite(B):
    """The successive Bareiss pivots are the leading principal minors."""
    A = [row[:] for row in B]
    previous = 1
    for k in range(len(A)):
        pivot = A[k][k]
        require(pivot > 0, "nonpositive leading minor")
        for i in range(k + 1, len(A)):
            for j in range(i, len(A)):
                numerator = A[i][j] * pivot - A[i][k] * A[k][j]
                entry, remainder = divmod(numerator, previous)
                require(remainder == 0, "inexact Bareiss division")
                A[i][j] = A[j][i] = entry
        previous = pivot


def load_certificate(path=None):
    with gzip.open(path or HERE / "certificate.json.gz", "rt") as source:
        c = json.load(source)
    den = c["denominator"]
    weights = c["degree_weights"]
    require(c["version"] == 1 and type(den) is int and den > 0, "invalid denominator")
    require(len(weights) == 8 and all(type(x) is int and x >= 0 for x in weights),
            "invalid vertex-degree multiplier")
    grams = {}
    for block in c["blocks"]:
        t, root, E, B = (block[k] for k in ("t", "root", "E", "B"))
        n = {0: 2, 2: 12, 4: 64}[t]
        d = len(B)
        require(len(E) == n and 0 < d <= n and all(len(row) == d for row in E + B),
                "invalid block dimensions")
        require(all(type(v) is int for row in E + B for v in row), "noninteger matrix")
        require(all(B[i][j] == B[j][i] for i in range(d) for j in range(i)), "asymmetric matrix")
        positive_definite(B)
        rows = [[(i, x) for i, x in enumerate(row) if x] for row in E]
        # G = E B E^T is the numerator of the Gram matrix.
        left = [[sum(x * B[i][j] for i, x in row) for j in range(d)] for row in rows]
        G = [[sum(v[j] * y for j, y in row) for row in rows] for v in left]
        require((t, root) not in grams, "repeated block")
        grams[t, root] = G
    require(set(grams) == {(0, 0), (2, 0), (4, 0), (4, 1), (4, 3), (4, 7), (4, 15)},
            "unexpected root catalogue")
    return den, weights, grams


def image_tables():
    """For every vertex permutation, move four five-bit pieces of a labelled graph."""
    orders = list(permutations(range(6)))
    bits = [[1 << INDEX[tuple(sorted(p[i] for i in e))] for p in orders] for e in TRIPLES]
    tables = []
    for j in range(0, 20, 5):
        piece = [[0] * len(orders)]
        for a in range(1, 32):
            b = a & -a
            piece.append([x | y for x, y in zip(piece[a - b], bits[j + b.bit_length() - 1])])
        tables.append(piece)
    return tables


def images(h, tables):
    words = [table[(h >> (5 * k)) & 31] for k, table in enumerate(tables)]
    return tuple(x | y | z | w for x, y, z, w in zip(*words))


def allowed_turan(a, b, c):
    if len({a, b, c}) == 3:
        return True
    if a == b:
        return c == (a + 1) % 3
    if a == c:
        return b == (a + 1) % 3
    return b == c and a == (b + 1) % 3


def verify(slack_path=None, certificate_path=None):
    den, w, grams = load_certificate(certificate_path)
    test_h = sum(1 << INDEX[e] for e in EDGES)
    test_j = sum(1 << INDEX[e] for e in IDENTIFIED)
    require(len(IDENTIFIED) == 7, "wrong five-vertex quotient")
    successes = sum(allowed_turan(*c) for c in product(range(3), repeat=3))
    copies = sum(all(allowed_turan(*(c[i] for i in e)) for e in EDGES)
                 for c in product(range(3), repeat=6))
    require(successes == 15 and copies == 0, "lower-bound construction failed")
    tables = image_tables()
    seen = bytearray(1 << 20)
    G0, G2 = grams[0, 0], grams[2, 0]
    G4 = [grams.get((4, r)) for r in range(16)]
    # Two fixed roots, with two unordered tail vertices.
    flag2 = [(x & 1) + ((x >> 1) & 1) + 3 * ((x >> 2) & 1) + 6 * ((x >> 3) & 1)
             for x in range(16)]
    marked4 = [(x & 7).bit_count() + 4 * (x >> 3) for x in range(16)]
    all_types = single_free = tetra = tight = 0
    slacks = []
    for h in range(1 << 20):
        if seen[h]:
            continue
        orbit = images(h, tables)
        for x in orbit:
            seen[x] = 1
        all_types += 1
        if any(x & test_h == test_h for x in orbit):
            continue
        single_free += 1
        if any(x & test_j == test_j for x in orbit):
            continue
        tetra += any(x & 15 == 15 for x in orbit)
        square = degree = 0
        for x in orbit:
            root = x & 15
            square += G0[x & 1][(x >> 19) & 1]
            right = ((x >> 4) & 1) + ((x >> 10) & 1) + 3 * ((x >> 16) & 1) + 6 * ((x >> 17) & 1)
            square += G2[flag2[root]][right]
            if G4[root] is not None:
                square += G4[root][(x >> 4) & 63][(x >> 10) & 63]
            degree += w[marked4[root]] * (9 * ((x >> 16) & 1) - 5)
        numerator = (7200 - 648 * h.bit_count()) * den - 18 * square - 2 * degree
        require(numerator >= 0, f"negative slack for graph mask {h}")
        tight += numerator == 0
        slacks.append((h, numerator))
    require(seen.count(1) == 1 << 20 and all_types == 2136, "incomplete six-vertex catalogue")
    if slack_path is not None:
        slack_path.write_text("".join(f"{h} {s}\n" for h, s in slacks))
    return dict(lower="5/9", upper="5/9", labelled_graphs=len(seen), all_classes=all_types,
                H10_free_classes=single_free, checked_classes=len(slacks), containing_K4=tetra,
                tight=tight, strict=len(slacks)-tight, minimum_positive=min(s for _, s in slacks if s),
                slack_denominator=12960*den, psd_blocks=len(grams))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slacks", type=Path, help="write one integer numerator per permitted graph")
    parser.add_argument("--certificate", type=Path, help="check another certificate in the same format")
    args = parser.parse_args()
    print(json.dumps(verify(args.slacks, args.certificate), indent=2))
