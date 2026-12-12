"""Check the finite assertions in the two stability proofs, using the enclosed density certificates."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import combinations, product
import json
from math import comb
import os
from pathlib import Path

import numpy as np

FIVE = Path(__file__).resolve().parents[1] / "five"
H10 = Path(__file__).resolve().parents[1] / "h10"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def adjacency(g):
    n = ord(g[0]) - 63
    rows = [0] * n
    for j in range(n):
        for i in range(j):
            k = j * (j - 1) // 2 + i
            if (ord(g[1 + k // 6]) - 63) >> (5 - k % 6) & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    return tuple(rows)


def isolated_and_multipartite(rows):
    active = sum(1 << i for i, neighbors in enumerate(rows) if neighbors)
    classes = {}
    for i, neighbors in enumerate(rows):
        if neighbors:
            classes[neighbors] = classes.get(neighbors, 0) | (1 << i)
    return all((active ^ neighbors) == part for neighbors, part in classes.items())


def orientations(rows):
    """Membership in the switched-cluster family and in its graph complements."""
    anchor = len(rows) - 1
    vertices = (1 << anchor) - 1
    odds = []
    for i, neighbors in enumerate(rows[:-1]):
        incident = rows[anchor] >> i & 1
        odds.append((neighbors ^ rows[anchor] ^ (vertices if incident else 0)) & (vertices ^ (1 << i)))
    evens = [row ^ (vertices ^ (1 << i)) for i, row in enumerate(odds)]
    return isolated_and_multipartite(evens), isolated_and_multipartite(odds)


def delete(rows, i):
    below = (1 << i) - 1
    return tuple((v & below) | ((v >> (i + 1)) << i) for j, v in enumerate(rows) if j != i)


def check_extensions(rows):
    n = len(rows)
    for mask in range(1 << n):
        extended = tuple(v | (((mask >> i) & 1) << n) for i, v in enumerate(rows)) + (mask,)
        if any(orientations(extended)):
            continue
        if all(any(orientations(delete(extended, i))) for i in range(n)):
            raise ValueError(f"nine-vertex obstruction with permissible eight-vertex deck: {extended}")
    return 1 << n


def check_regularity():
    blocks = json.loads(gzip.decompress((FIVE / "flags.json.gz").read_bytes()))
    scale = json.loads((FIVE / "certificate.json").read_bytes())["basis_denominator"]
    counts = 0
    with np.load(FIVE / "factors.npz", allow_pickle=False) as factors:
        for k, b in enumerate(blocks):
            if b["t"] != 6:
                continue
            E = factors[f"E{k}"].astype(object)
            flag = b["flag"]
            require(sorted(flag) == list(range(64)), "unexpected six-root flag order")
            signs = np.empty((64, 6), dtype=object)
            for s, i in enumerate(flag):
                signs[i] = [1 - 2 * ((s >> a) & 1) for a in range(6)]
            # Find a diagonal submatrix with diagonal +/-scale. Its rows give
            # integer coefficient vectors, then check the full matrix identity.
            coefficients = {}
            for i, row in enumerate(E):
                nonzero = [j for j, e in enumerate(row) if e]
                if len(nonzero) == 1:
                    j = nonzero[0]
                    if abs(row[j]) == scale:
                        coefficients[j] = (row[j] // scale) * signs[i]
            require(len(coefficients) == E.shape[1], "missing integer pivot")
            U = np.array([coefficients[j] for j in range(E.shape[1])], dtype=object)
            require(np.array_equal(E @ U, scale * signs), f"degree identity failed in block {k}")
            counts += 1
    require(counts == 156, "incomplete six-root catalogue")
    return counts


def check_ei(workers):
    raw = gzip.decompress((FIVE / "slacks.txt.gz").read_bytes()).decode().splitlines()
    catalogue = (FIVE / "hosts.g6").read_text().splitlines()
    require([r.split()[0] for r in raw] == catalogue, "host order differs")
    blocks = check_regularity()
    allowed = []
    kinds = Counter()
    for line in raw:
        name, value = line.split()
        rows, slack = adjacency(name), int(value)
        kinds_here = orientations(rows)
        require(slack >= 0 and (slack == 0) == any(kinds_here), f"eight-vertex mismatch for {name}")
        kinds[kinds_here] += 1
        if slack == 0:
            allowed.append(rows)
    if workers == 1:
        examined = sum(map(check_extensions, allowed))
    else:
        with ProcessPoolExecutor(workers) as pool:
            examined = sum(pool.map(check_extensions, allowed, chunksize=4))
    require(len(raw) == 12346 and len(allowed) == 465 and examined == 119040, "incomplete enumeration")
    occupancies = ["00000", "00001", "00011", "00012", "00112", "00123", "01234"]
    successes = {}
    for parts in occupancies:
        successes[parts] = sum(
            sum((parts[i] == parts[j]) ^ (s[i] != s[j]) for i, j in combinations(range(5), 2)) == 5
            for s in product((0, 1), repeat=5))
    require(list(successes.values()) == [0, 0, 0, 18, 0, 18, 0], "five-vertex event mismatch")
    return dict(hosts=len(raw), zero_slack=len(allowed), cluster_only=kinds[True, False],
                complement_only=kinds[False, True], both=kinds[True, True], neither=kinds[False, False],
                extensions_checked=examined, exceptions=0, regularity_blocks=blocks,
                exact_degree_column_identities=6 * blocks, five_vertex_sign_counts=successes)


def check_h10():
    raw = gzip.decompress((H10 / "slacks.txt.gz").read_bytes()).decode().splitlines()
    scale = json.loads((H10 / "verification.json").read_bytes())["slack_denominator"]
    tetrahedra = [sum(1 << (comb(k, 3) + comb(j, 2) + i) for i, j, k in combinations(four, 3))
                  for four in combinations(range(6), 4)]
    tetra_slacks, zeros = [], 0
    for line in raw:
        h, s = map(int, line.split())
        require(s >= 0, "negative density slack")
        zeros += s == 0
        if any(h & tet == tet for tet in tetrahedra):
            tetra_slacks.append(s)
    require((len(raw), len(tetra_slacks), zeros) == (1503, 557, 17), "incomplete H10 catalogue")
    require(27 * min(tetra_slacks) > scale, "tetrahedron slack does not exceed 1/27")
    return dict(hosts=len(raw), zero_slack=zeros, with_tetrahedron=len(tetra_slacks),
                tight_with_tetrahedron=tetra_slacks.count(0), min_tetrahedron_numerator=min(tetra_slacks),
                denominator=scale)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 1))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    print(json.dumps(dict(EI_05_05=check_ei(args.workers), HT_BT_H10=check_h10()), indent=2))
