"""Check the equality support and the two kernel statements used for stability."""
from fractions import Fraction
import gzip
from itertools import combinations, permutations, product
import json
from math import comb, prod
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
WEIGHTS = (1, 1, 2, 2, 2, 2)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def edge(x, y):
    i, j = sorted((x, y))
    return comb(j, 2) + i


def restrictions():
    tests = []
    for n, edges in ((3, [(0, 1), (0, 2), (1, 2)]),
                     (4, [(0, 1), (1, 2), (2, 3)]),
                     (7, [(0, 1), (2, 3), (4, 5)])):
        for vertices in combinations(range(8), n):
            positions = sum(1 << edge(x, y) for x, y in combinations(vertices, 2))
            masks = {sum(1 << edge(p[i], p[j]) for i, j in edges)
                     for p in permutations(vertices)}
            tests.append((positions, masks))
    return tests


def support():
    tests = restrictions()
    names = (HERE / "hosts.g6").read_text().splitlines()
    tight = 0
    with gzip.open(HERE / "slacks.txt.gz", "rt") as f:
        rows = [line.split() for line in f]
    require([row[0] for row in rows] == names and len(rows) == 12346, "host order differs")
    for name, value in rows:
        m = sum(((ord(name[1+i//6])-63) >> (5-i%6) & 1) << i for i in range(28))
        good = not any((m & bits) in forbidden for bits, forbidden in tests)
        numerator = int(value)
        require(numerator >= 0 and (numerator == 0) == good, "wrong support for " + name)
        tight += good
    require(tight == 37, "unexpected equality count")
    return tight


def rank_mod_prime(array, prime=1000003):
    # All reduced entries are < prime, so products and differences fit int64.
    a = np.asarray(array, dtype=np.int64) % prime
    pivot = 0
    for col in range(a.shape[1]):
        indices = np.flatnonzero(a[pivot:, col])
        if not len(indices):
            continue
        k = pivot + int(indices[0])
        a[[pivot, k]] = a[[k, pivot]]
        a[pivot] = a[pivot] * pow(int(a[pivot, col]), -1, prime) % prime
        a[pivot+1:] = (a[pivot+1:] - a[pivot+1:, col:col+1]*a[pivot]) % prime
        pivot += 1
    return pivot


def distribution(block, roots):
    t = len(roots)
    size = (8+t)//2
    weights = np.zeros(block["n"], dtype=object)
    for tail in product(range(6), repeat=size-t):
        parts = roots + tail
        code = sum(1 << (edge(i, j) - comb(t, 2)) for j in range(t, size) for i in range(j)
                   if (parts[i] ^ parts[j]) == 1)
        weights[block["flag"][code]] += prod(WEIGHTS[i] for i in tail)
    require(sum(weights) == 10**(size-t), "invalid distribution")
    return weights


def by_flag(block, observable):
    values = [None] * block["n"]
    for raw, i in enumerate(block["flag"]):
        v = observable(raw)
        require(values[i] in (None, v), "observable depends on a tail labelling")
        values[i] = v
    require(None not in values, "unrepresented flag")
    return np.array(values, dtype=object)


def tail_degree(raw, root):
    return sum((raw >> (edge(root, j) - 1)) & 1 for j in range(2, 5))


def main():
    tight = support()
    with gzip.open(HERE / "flags.json.gz", "rt") as f:
        flags = json.load(f)
    ids = {(b["t"], b["root"]): i for i, b in enumerate(flags)}
    with np.load(HERE / "factors.npz", allow_pickle=False) as arrays:
        b0, be = ids[0, 0], ids[2, 1]
        E0, Ee = arrays[f"E{b0}"], arrays[f"E{be}"]
    rootless, rooted = flags[b0], flags[be]
    u = distribution(rootless, ())
    small, large = distribution(rooted, (0, 1)), distribution(rooted, (2, 3))
    require(E0.shape == (11, 10) and rank_mod_prime(E0) == 10, "unrooted rank")
    require(Ee.shape == (120, 118) and rank_mod_prime(Ee) == 118, "edge-rooted rank")
    require(np.all(E0.T @ u == 0), "unrooted null vector")
    require(np.all(Ee.T @ small == 0) and np.all(Ee.T @ large == 0), "rooted null vectors")
    degree = by_flag(rooted, lambda raw: tail_degree(raw, 0))
    by_edge = [Fraction(int(degree @ v), 3*int(sum(v))) for v in (small, large)]
    require(by_edge == [Fraction(1, 10), Fraction(1, 5)], "root vectors not distinguished")
    counts = by_flag(rootless, int.bit_count)
    density = Fraction(int(counts @ u), 6*int(sum(u)))
    require(density == Fraction(9, 50), "wrong edge density")
    difference = by_flag(rooted, lambda raw: tail_degree(raw, 0)-tail_degree(raw, 1))
    # In a fixed pair of matched parts, its expectation is 150(x-1/10)(x-1/5).
    polynomial = by_flag(rooted, lambda raw: 50*comb(tail_degree(raw, 0), 2)
                         - 15*tail_degree(raw, 0) + 3)
    for v in (small, large):
        require(difference @ v == 0 and polynomial @ v == 0, "missing degree identity")
    solutions = [(k, l) for k in range(4) for l in range(4-k) if k+4*l == 9]
    require(solutions == [(1, 2)], "ambiguous component weights")
    print(f"template_hosts {tight}\nrootless_rank 10/11\nedge_root_rank 118/120"
          f"\nedge_density {density}\nendpoint_degrees {by_edge[0]} {by_edge[1]}"
          "\nsmall_components 1\nlarge_components 2")


if __name__ == "__main__":
    main()
