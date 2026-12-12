#!/usr/bin/env python3
"""Check the additional linear identities for stability of Graph 27.

Run with Python 3.10+ and either OR-04-27-proof.zip or its certificate.json.gz.
Only the Python standard library is needed. This supplements the original
density verifier, which checks the positive factors and all host inequalities.
No archive code is executed or extracted.
"""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import lcm
from pathlib import Path
from zipfile import ZipFile

DIGEST = "98c7d3c5168134d5d43870d5bc96b53909aae28fff5525ffa3729e5c772b9281"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_certificate(path):
    if path.is_dir():
        path = path / "certificate.json.gz"
    if path.suffix == ".zip":
        with ZipFile(path) as archive:
            data = archive.read("OR-04-27-proof/certificate.json.gz")
    else:
        data = path.read_bytes()
    check(sha256(data).hexdigest() == DIGEST, "Expected the four-block certificate")
    cert = json.loads(gzip.decompress(data))
    check(sorted(b["index"] for b in cert["blocks"]) == [1, 2, 41, 43], "Wrong blocks")
    return {b["index"]: b["E"] for b in cert["blocks"]}


def two_root_flags(root):
    # Codes 0, 1, 2 mean missing, forward and backward. The roots are 0, 1.
    # Sort representatives by the smaller code over the two tail orders.
    edges = [(0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]
    swap = [0, 1, 3, 2]
    result = []
    for h in range(3**5):
        g = [[0]*4 for _ in range(4)]
        g[0][1], g[1][0] = root, (-root) % 3
        for k, (u, v) in enumerate(edges):
            g[u][v] = (h // (3**k)) % 3
            g[v][u] = (-g[u][v]) % 3
        other = sum(g[swap[u]][swap[v]] * 3**k for k, (u, v) in enumerate(edges))
        if h <= other:
            result.append(g)
    check(len(result) == 126, "Wrong flag catalogue")
    return result


def locally_transitive(g):
    # Each in- and out-neighbourhood must admit a linear order with
    # an arc from every earlier vertex to every later vertex.
    for row in g:
        for state in (1, 2):
            side = [u for u in range(4) if row[u] == state]
            if not any(all(g[i][j] == 1 for i, j in combinations(p, 2))
                       for p in permutations(side)):
                return False
    return True


def coefficients(E, f):
    # Recover x from the rows having just one nonzero entry, then verify
    # every row of E x = f after clearing denominators.
    d = len(E[0])
    x = [None] * d
    check(len(E) == len(f) == 126 and all(len(row) == d for row in E), "Shape")
    for row, value in zip(E, f):
        support = [j for j, a in enumerate(row) if a]
        if len(support) == 1:
            j, = support
            x[j] = Fraction(value, row[j])
    check(None not in x, "Missing pivot")
    scale = lcm(*(a.denominator for a in x))
    z = [int(scale*a) for a in x]
    check(all(sum(a*b for a, b in zip(row, z)) == scale*y
              for row, y in zip(E, f)), "Column-space identity failed")
    return scale, z


def main(path):
    blocks = read_certificate(path)
    for root, name in ((0, "nonedge"), (1, "arc")):
        flags = two_root_flags(root)
        E = blocks[1 + root]
        check(len(E[0]) == (122 if root == 0 else 120), "Reduced dimension")
        for r in (0, 1):
            for state, sign in ((1, "out"), (2, "in")):
                f = [9 * sum(g[r][u] == state for u in (2, 3)) - 8 for g in flags]
                scale, z = coefficients(E, f)
                print(f"{name}, root {r}, {sign}: E z = {scale} f, max |z| = {max(map(abs, z))}")
        if root == 1:
            bad = [int(not locally_transitive(g)) for g in flags]
            check(sum(bad) == 84, "Bad flag count")
            scale, z = coefficients(E, bad)
            check(scale == 1 and set(z) <= {0, 1} and sum(z) == 84, "Indicator")
            # Check each individual bad flag, a stronger test than the sum.
            cols = set(zip(*E))
            for i, value in enumerate(bad):
                if value:
                    check(tuple(int(i == j) for j in range(126)) in cols, "Unit column")
            print("arc: all 84 bad flags have a unit column in E")
    print("Verified all eight degree identities and the local transitivity test.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path, help="OR-04-27-proof.zip, extracted folder, or certificate.json.gz")
    main(parser.parse_args().certificate)

