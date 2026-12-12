"""Recompute the exact correction weights from the rounded integer input.

Run sage -python rounding/rebuild.py rebuilt.json.gz from the package root.
Only the flag indexing routines are shared with the exhaustive verifier.
"""

import argparse
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
from sage.all import QQ, ZZ, matrix, vector
from scipy import sparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "certificate"))
import verify as flags


def pivot_counts(seed):
    """Count flags on every distinct labelling of each pivot graph."""
    hosts = seed["pivot_hosts"]
    perm = flags.permutation_tables()
    tables = flags.flag_tables(seed["blocks"])
    # Dummy weights suffice to build the one-root flag index.
    flags.SCALE = 1
    local_ids, _ = flags.local_table(seed["local_flags"], [1] * len(seed["local_flags"]))
    local = np.empty((len(hosts), len(seed["local_flags"])), dtype=np.int64)
    triangle = flags.edge(0, 6) | flags.edge(0, 7) | flags.edge(6, 7)
    orbit_sizes = []
    indices, multiplicities, indptr = [], [], [0]
    for row, host in enumerate(hosts):
        labelled = np.unique(perm[0][host & 127] | perm[1][(host >> 7) & 127]
                             | perm[2][(host >> 14) & 127] | perm[3][host >> 21])
        orbit_sizes.append(len(labelled))
        local_flag = local_ids[labelled & ((1 << 15) - 1)]
        hit = (labelled & triangle) == triangle
        local[row] = (8 * np.bincount(local_flag, minlength=local.shape[1])
                      - 27 * np.bincount(local_flag[hit], minlength=local.shape[1]))
        pieces = [(labelled >> shift) & 127 for shift in (0, 7, 14, 21)]
        used = 0
        for ids, offsets, project in tables:
            first = labelled & (len(ids) - 1)
            second = (project[0, pieces[0]] | project[1, pieces[1]]
                      | project[2, pieces[2]] | project[3, pieces[3]])
            active = offsets[first] >= 0
            a, b = ids[first[active]], ids[second[active]]
            hi = np.maximum(a, b)
            pair = offsets[first[active]] + hi * (hi + 1) // 2 + np.minimum(a, b)
            keys, count = np.unique(pair, return_counts=True)
            indices.append(keys)
            multiplicities.append(count)
            used += len(keys)
        indptr.append(indptr[-1] + used)
    width = sum(len(b["flags"]) * (len(b["flags"]) + 1) // 2 for b in seed["blocks"])
    counts = sparse.csr_matrix((np.concatenate(multiplicities), np.concatenate(indices),
                                indptr), shape=(len(hosts), width))
    return orbit_sizes, local, counts.tocsc()


def integer_dot(counts, values):
    """Multiply a CSR count matrix by a vector using arbitrary-size integers."""
    result = np.zeros(counts.shape[0], dtype=object)
    nonempty = np.diff(counts.indptr) != 0
    if np.any(nonempty):
        products = counts.data.astype(object) * values[counts.indices]
        result[nonempty] = np.add.reduceat(products, counts.indptr[:-1][nonempty])
    return result


def equality_system(seed):
    sizes, local, counts = pivot_counts(seed)
    rhs = np.array([(19*28 - 27*h.bit_count()) * seed["initial_scale"] * n
                    for h, n in zip(seed["pivot_hosts"], sizes)], dtype=object)
    rhs -= 28 * (local @ np.array(seed["initial_local"], dtype=object))
    columns = [28 * local[:, i] for i in seed["local_directions"]]
    start = 0
    for block in seed["blocks"]:
        n = len(block["flags"])
        lower = np.tril_indices(n)
        stop = start + len(lower[0])
        part = counts[:, start:stop].tocsr()
        start = stop
        factor = block["factor"]
        f = matrix(ZZ, n, len(factor[0]), [entry for row in factor for entry in row])
        gram = np.array((f * f.transpose()).list(), dtype=object).reshape(n, n)
        rhs -= 756 * integer_dot(part, gram[lower])
        for direction in block["directions"]:
            v = np.array(direction, dtype=object)
            columns.append(756 * integer_dot(part, v[lower[0]] * v[lower[1]]))
    return np.column_stack(columns), rhs


def solve_weights(coefficients, rhs):
    if coefficients.shape != (len(rhs), len(rhs)):
        raise ValueError("the pivot system must be square")
    divisors = [math.gcd(*map(int, col)) for col in coefficients.T]
    if min(divisors) <= 0:
        raise ValueError("zero pivot column")
    reduced = coefficients // np.array(divisors, dtype=object)
    a = matrix(ZZ, reduced.tolist())
    if a.rank() != len(rhs):
        raise ValueError("dependent pivot equations")
    z = a.change_ring(QQ).solve_right(vector(ZZ, rhs.tolist()))
    weights = [value / d for value, d in zip(z, divisors)]
    if min(weights) <= 0:
        raise ValueError("nonpositive correction")
    denominator = math.lcm(*(int(w.denominator()) for w in weights))
    return denominator, [int(w * denominator) for w in weights]


def rebuild(seed):
    coefficients, rhs = equality_system(seed)
    denominator, corrections = solve_weights(coefficients, rhs)
    weights = iter(corrections)
    local = [v * denominator for v in seed["initial_local"]]
    for i in seed["local_directions"]:
        local[i] += next(weights)
    blocks = []
    for block in seed["blocks"]:
        extra = [dict(vector=d, weight=next(weights)) for d in block["directions"]]
        blocks.append(dict(roots=block["roots"], root=block["root"], flags=block["flags"],
                           factor=block["factor"], extra=extra))
    if next(weights, None) is not None:
        raise ValueError("unused correction")
    return dict(version=1, order=8, scale=denominator * seed["initial_scale"],
                base_weight=denominator, hosts=seed["hosts"], blocks=blocks,
                local_flags=seed["local_flags"], local_weights=local)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=Path, default=HERE / "seed.json.gz")
    args = parser.parse_args()
    with gzip.open(args.seed, "rt", encoding="ascii") as src:
        seed = json.load(src)
    print(f"Rebuilding the {len(seed['pivot_hosts'])} pivot equations.", flush=True)
    result = rebuild(seed)
    with args.output.open("wb") as dest:
        with gzip.GzipFile(filename="", fileobj=dest, mode="wb", mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps(result, separators=(",", ":")).encode("ascii"))
    print(f"Wrote the rational certificate to {args.output}.")


if __name__ == "__main__":
    main()
