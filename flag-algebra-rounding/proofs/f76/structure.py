"""Verify the template's density polynomial and the zero-slack obstruction list."""
from fractions import Fraction
import gzip
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path


DATA = Path(__file__).resolve().parent
TARGET = [(0,1), (0,3), (0,4), (0,5), (1,3), (1,4), (3,5), (4,5)]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def bit(i, j):
    a, b = sorted((i, j))
    return 1 << (comb(b, 2) + a)


def orbit(vertices, edges):
    return {sum(bit(p[i], p[j]) for i, j in edges) for p in permutations(vertices)}


def support():
    patterns = [(4, list(combinations(range(4), 2))),
                (4, [(0,1), (1,2), (2,3)]),
                (4, [(0,1), (1,2), (0,2), (0,3)]),
                (5, [(0,1), (2,3)])]
    tests = []
    for n, edges in patterns:
        for subset in combinations(range(8), n):
            positions = sum(bit(i, j) for i, j in combinations(subset, 2))
            tests.append((positions, orbit(subset, edges)))
    names = (DATA / "hosts.g6").read_text().splitlines()
    with gzip.open(DATA / "slacks.txt.gz", "rt") as f:
        rows = [line.split() for line in f]
    check(len(rows) == 12346 and [r[0] for r in rows] == names, "catalogue mismatch")
    good = 0
    for name, a, b in rows:
        mask = sum(((ord(name[1+k//6])-63) >> (5-k%6) & 1) << k for k in range(28))
        allowed = not any((mask & subset) in excluded for subset, excluded in tests)
        check(allowed == (int(a) == int(b) == 0), "support mismatch on " + name)
        good += allowed
    check(good == 53, "wrong number of sharp hosts")
    return good


def density_coefficients():
    target = orbit(range(6), TARGET)
    edges = [(i, j, bit(i,j)) for i, j in combinations(range(6), 2)]
    counts = [0]*7
    for parts in product(range(6), repeat=6):
        mask = sum(w for i, j, w in edges
                   if parts[i]//3 == parts[j]//3 and parts[i] != parts[j])
        if mask in target:
            counts[sum(p < 3 for p in parts)] += 1
    coefficients = [Fraction(v, 3**6) for v in counts]
    check(coefficients == [0, Fraction(20, 9), 0, 0, 0, Fraction(20, 9), 0],
          "wrong density polynomial")
    return counts


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 10*b*d, a*d + b*c


def optimal_value():
    u = (Fraction(2, 3), Fraction(-1, 6))
    t = mul(u, u)
    check((6*t[0]-8*u[0]+1, 6*t[1]-8*u[1]) == (0, 0), "stationarity")
    w = mul(u, t)
    value = (Fraction(20, 9)*(u[0]-4*t[0]+2*w[0]),
             Fraction(20, 9)*(u[1]-4*t[1]+2*w[1]))
    check(value == (Fraction(-280, 243), Fraction(100, 243)), "exact value")
    return value


if __name__ == "__main__":
    print("template_hosts", support())
    print("six_point_counts_by_first_component", *density_coefficients())
    print("optimal_value_coefficients", *optimal_value())
