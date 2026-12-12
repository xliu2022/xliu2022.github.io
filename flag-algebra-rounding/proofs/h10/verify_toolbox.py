"""Second enumeration with FlagAlgebraToolbox, Sage integer matrices, and unordered root subsets."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import combinations, permutations
import json
import math
import multiprocessing
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from sage.all import ZZ, matrix
from sage.algebras.combinatorial_theory import Theory

HERE = Path(__file__).resolve().parent
VERTICES = tuple(range(6))
TRI = tuple((i, j, k) for k in VERTICES for j in range(k) for i in range(j))
PAIRS4 = tuple((i, j) for j in range(4) for i in range(j))
TRI4 = tuple(combinations(range(4), 3))
H_EDGES = [tuple(int(i) - 1 for i in s) for s in "123 124 134 125 135 245 236 246 346 456".split()]
# Apex 0 covers all pairs of 1,2,3,4. Also require the leaf triple 1,3,4.
J_EDGES = [(0, i, j) for i, j in combinations(range(1, 5), 2)] + [(1, 3, 4)]


def load(path):
    with gzip.open(path, "rt") as f:
        c = json.load(f)
    G = {}
    for b in c["blocks"]:
        E, B = matrix(ZZ, b["E"]), matrix(ZZ, b["B"])
        if not B.is_symmetric() or not B.is_positive_definite():
            raise ValueError("invalid Gram block")
        M = E * B * E.T
        G[b["t"], b["root"]] = [[int(x) for x in row] for row in M.rows()]
    if len(c["degree_weights"]) != 8 or min(c["degree_weights"]) < 0 or c["denominator"] <= 0:
        raise ValueError("invalid scaling or multiplier")
    return c["denominator"], c["degree_weights"], G


def edge(E, a, b, c):
    return tuple(sorted((a, b, c))) in E


def flag(E, roots, tail):
    if not roots:
        return int(tuple(tail) in E)
    if len(roots) == 2:
        a, b = roots
        x, y = tail
        return (int(edge(E, a, b, x)) + int(edge(E, a, b, y))
                + 3 * edge(E, a, x, y) + 6 * edge(E, b, x, y))
    return sum(1 << k for k, (i, j) in enumerate(PAIRS4) if edge(E, roots[i], roots[j], tail[0]))


def recount(edges):
    E = set(edges)
    squares = 0
    for t in (0, 2, 4):
        q = (6 - t) // 2
        weight = 2 * math.factorial(q) ** 2
        for subset in combinations(VERTICES, t):
            rest = tuple(i for i in VERTICES if i not in subset)
            splits = [(left, tuple(i for i in rest if i not in left))
                      for left in combinations(rest, q) if rest[0] in left]
            for roots in permutations(subset):
                typ = 0
                if t == 4:
                    typ = sum(1 << k for k, (a, b, c) in enumerate(TRI4)
                              if edge(E, roots[a], roots[b], roots[c]))
                gram = GRAMS.get((t, typ))
                if gram is not None:
                    for left, right in splits:
                        squares += weight * gram[flag(E, roots, left)][flag(E, roots, right)]

    degree = 0
    for marked in VERTICES:
        for core in combinations(tuple(i for i in VERTICES if i != marked), 3):
            outside = [i for i in VERTICES if i != marked and i not in core]
            key = sum(edge(E, marked, a, b) for a, b in combinations(core, 2)) + 4 * (core in E)
            degree += 12 * WEIGHTS[key] * (9 * edge(E, marked, *outside) - 5)
    numerator = (7200 - 648 * len(E)) * DEN - 18 * squares - 2 * degree
    if numerator < 0:
        raise ValueError(f"negative slack for {edges}")
    ids = [TRI.index(e) for e in edges]
    representative = min(sum(bits[i] for i in ids) for bits in IMAGES)
    return representative, numerator


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 1))
    parser.add_argument("--slacks", type=Path)
    parser.add_argument("--certificate", type=Path, default=HERE / "certificate.json.gz")
    args = parser.parse_args()
    global DEN, WEIGHTS, GRAMS, IMAGES
    DEN, WEIGHTS, GRAMS = load(args.certificate)
    IMAGES = [[1 << TRI.index(tuple(sorted(p[i] for i in e))) for e in TRI]
              for p in permutations(VERTICES)]
    with TemporaryDirectory(prefix="h10-toolbox-") as tmp:
        theory = Theory("H10CertificateCheck", arity=3, relation_name="edges")
        theory._calcs_dir = lambda: tmp
        theory.no_question()
        theory.printlevel(0)
        # Patterns specify present edges only. Additional host edges are permitted.
        theory.exclude([theory.pattern(5, edges=J_EDGES), theory.pattern(6, edges=H_EDGES)])
        graphs = [tuple(tuple(sorted(map(int, e))) for e in g.blocks("edges"))
                  for g in theory.generate(6)]
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        rows = sorted(pool.map(recount, graphs, chunksize=8))
    if len(rows) != 1503 or len({h for h, s in rows}) != len(rows):
        raise ValueError("unexpected host catalogue")
    if args.slacks:
        args.slacks.write_text("".join(f"{h} {s}\n" for h, s in rows))
    signs = Counter(s == 0 for _, s in rows)
    print(f"hosts {len(rows)}\ntight {signs[True]}\nstrict {signs[False]}\n"
          f"minimum_positive {min(s for _, s in rows if s)}\nslack_denominator {12960 * DEN}")


if __name__ == "__main__":
    main()
