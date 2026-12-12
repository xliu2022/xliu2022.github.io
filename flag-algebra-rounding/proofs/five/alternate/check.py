"""Separate Sage/FLINT verifier with unordered root subsets and symmetry counts."""
import argparse
from collections import defaultdict
import gzip
from itertools import permutations
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from sage.all import ZZ, matrix

HERE = Path(__file__).resolve().parent
DATA = HERE.parent


def pairs(n):
    return n * (n - 1) // 2


def permute(mask, order):
    result = 0
    for j, y in enumerate(order):
        for i, x in enumerate(order[:j]):
            a, b = sorted((x, y))
            result |= (mask >> (pairs(b) + a) & 1) << (pairs(j) + i)
    return result


def canonical_codes(block):
    t, root = block["t"], block["root"]
    q = (8 - t) // 2
    orders = [(permute(root, p), p) for p in permutations(range(t))]
    representative, order = min(orders)
    orbit = math.factorial(t) // sum(v == representative for v, _ in orders)
    tails = list(permutations(range(t, t + q)))
    codes = np.full(len(block["flag"]), -1, dtype=np.int32)
    for raw, column in enumerate(block["flag"]):
        mask = root | raw << pairs(t)
        canonical = min(permute(mask, order + tail) >> pairs(t) for tail in tails)
        if codes[canonical] not in (-1, column):
            raise ValueError("inconsistent flag lookup")
        codes[canonical] = column
    return (t << 16) | representative, orbit, codes


def matrices():
    with gzip.open(DATA / "flags.json.gz", "rt") as f:
        blocks = json.load(f)
    info = json.loads((DATA / "certificate.json").read_text())
    bits, common = info["factor_bits"], int(info["correction_denominator"])
    corrections = defaultdict(list)
    for b, i, j, v in info["corrections"]:
        corrections[b].append((i, j, int(v)))
    grams = {}
    with np.load(DATA / "factors.npz", allow_pickle=False) as arrays:
        for b, block in enumerate(blocks):
            E, L = matrix(ZZ, arrays[f"E{b}"]), matrix(ZZ, arrays[f"L{b}"])
            n = L.nrows()
            R = matrix(ZZ, n, n)
            for i, j, v in corrections[b]:
                R[i, j] = R[j, i] = v
            reserve = common << (2 * bits - info["reserve_bits"][b])
            for i in range(n):
                R[i, i] += reserve
                if R[i, i] <= sum(abs(R[i, j]) for j in range(n) if j != i):
                    raise ValueError("diagonal dominance failed")
            X = E * L
            G = common * X * X.T + E * R * E.T
            tag, orbit, codes = canonical_codes(block)
            if tag in grams:
                raise ValueError("duplicate canonical root")
            grams[tag] = (orbit, codes, np.array([int(x) for x in G.list()],
                                                  dtype=object).reshape(block["n"], block["n"]))
    denominator = 2 * math.factorial(8) * info["basis_denominator"] ** 2 * common * (1 << (2 * bits))
    return grams, denominator


def mask(g):
    return sum(((g[1 + i // 6] - 63) >> (5 - i % 6) & 1) << i for i in range(28))


def graph6(m):
    return bytes([71] + [63 + sum(((m >> (p + i)) & 1) << (5 - i) for i in range(6))
                         for p in range(0, 28, 6)])


def contributions(raw, grams, nrows):
    segments = []
    sizes = []
    pos = 0
    for _ in range(nrows):
        n = int(raw[pos])
        segments.append(raw[pos + 1:pos + 1 + 4 * n].reshape(-1, 4))
        sizes.append(n)
        pos += 1 + 4 * n
    if pos != len(raw):
        raise ValueError("invalid product counter output")
    terms = np.concatenate(segments)
    rows = np.repeat(np.arange(nrows, dtype=np.int32), sizes)
    perm = np.argsort(terms[:, 0], kind="stable")
    entries, rows = terms[perm], rows[perm]
    tags, starts = np.unique(entries[:, 0], return_index=True)
    if set(tags) != set(grams):
        raise ValueError("unmatched root types")
    sums = np.zeros(nrows, dtype=object)
    for tag, counts, hosts in zip(tags, np.split(entries, starts[1:]), np.split(rows, starts[1:])):
        orbit, cols, G = grams[tag]
        i, j = cols[counts[:, 1]], cols[counts[:, 2]]
        if i.min() < 0 or j.min() < 0 or np.any(counts[:, 3] % orbit):
            raise ValueError("invalid multiplicities")
        which, offsets = np.unique(hosts, return_index=True)
        sums[which] += np.add.reduceat(G[i, j] * ((counts[:, 3] // orbit).astype(object)), offsets)
    return sums


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 1))
    p.add_argument("--slacks", type=Path)
    args = p.parse_args()
    grams, den = matrices()
    hosts = (DATA / "hosts.g6").read_bytes().splitlines()
    masks = list(map(mask, hosts))
    complement = [graph6(((1 << 28) - 1) ^ x) for x in masks]
    with tempfile.TemporaryDirectory(prefix="ei55-product-recount-") as name:
        tmp = Path(name)
        exe, counts = tmp / "products", tmp / "counts"
        subprocess.run(["g++", "-O3", "-std=c++17", "-fopenmp", str(HERE / "products.cpp"),
                        "-o", str(exe)], check=True)
        with counts.open("wb") as out:
            subprocess.run([str(exe)], input=b"\n".join(hosts + complement) + b"\n", stdout=out,
                           env={**os.environ, "OMP_NUM_THREADS": str(args.workers)}, check=True)
        values = contributions(np.memmap(counts, dtype=np.int32, mode="r"), grams, 2 * len(hosts))
    from itertools import combinations
    five = [sum(1 << (pairs(j) + i) for i, j in combinations(v, 2))
            for v in combinations(range(8), 5)]
    own, other = np.split(values, 2)
    slacks = [den * 45 // 128 - den // 56 * sum((m & f).bit_count() == 5 for f in five) - a - b
              for m, a, b in zip(masks, own, other)]
    if min(slacks) < 0:
        raise ValueError("negative host slack")
    if args.slacks:
        with args.slacks.open("w") as out:
            for g, v in zip(hosts, slacks):
                print(g.decode(), v, file=out)
    print(f"hosts {len(hosts)}\ntight {slacks.count(0)}\nminimum_positive_numerator "
          f"{min(v for v in slacks if v)}\nslack_denominator {den}\nupper 45/128")


if __name__ == "__main__":
    main()
