"""Verify the 19/27 tetrahedron covering bound using integers and NumPy.

Run python3 verify.py. Use --jobs 1 on systems without fork.
The input contains Gram factors and local multipliers. All graph counts are
reconstructed from labelled graphs, independently of the SDP and its tables.
"""

import argparse
import gzip
import json
import math
import multiprocessing
import os
from itertools import combinations, permutations
from pathlib import Path

import numpy as np


def require(test, message):
    if not test:
        raise ValueError(message)


def reject_number(token):
    raise ValueError(f"Expected an integer, found {token}")


def edge(i, j):
    a, b = sorted((i, j))
    return 1 << (b * (b - 1) // 2 + a)


def induced(mask, vertices):
    """Relabel the induced graph in the given order."""
    return sum(edge(i, j) for j, b in enumerate(vertices) for i in range(j)
               if mask & edge(vertices[i], b))


def permutation_tables():
    orders = list(permutations(range(8)))
    pairs = [(i, j) for j in range(8) for i in range(j)]
    chunks = []
    for start in range(0, 28, 7):
        images = np.array([[edge(p[i], p[j]) for p in orders]
                           for i, j in pairs[start:start+7]], dtype=np.int32)
        table = np.zeros((128, len(orders)), dtype=np.int32)
        for code in range(1, 128):
            bit = code & -code
            table[code] = table[code ^ bit] | images[bit.bit_length()-1]
        chunks.append(table)
    return chunks


def gram(block):
    """Return the packed lower triangle of the numerator of a PSD matrix."""
    n = len(block["flags"])
    factor = np.array(block["factor"], dtype=object)
    require(factor.ndim == 2 and factor.shape[0] == n, "invalid factor shape")
    q = BASE_WEIGHT * (factor @ factor.T)
    for term in block["extra"]:
        weight = term["weight"]
        vec = np.array(term["vector"], dtype=object)
        require(weight >= 0 and vec.shape == (n,), "invalid weighted square")
        q += weight * np.outer(vec, vec)
    return q[np.tril_indices(n)]


def check_degree_span(block):
    """Show over Q that the first root's centered degree is in the Gram column space."""
    target = [9 * sum(bool(mask & edge(0, j)) for j in (2, 3, 4)) - 19
              for mask in block["flags"]]
    rows = [row + [value] for row, value in zip(block["factor"], target)]
    width = len(rows[0]) - 1
    require(len(rows) == 120 and width < len(rows), "invalid two-root matrix")
    require(all(len(row) == width + 1 for row in rows), "unequal row lengths")
    previous_pivot = 1
    # Fraction-free elimination on the factor augmented by the target. The
    # remaining rows of the final column must be zero for equal ranks.
    for col in range(width):
        index = next((r for r in range(col, len(rows)) if rows[r][col]), None)
        require(index is not None, "dependent Gram columns in the two-root block")
        rows[col], rows[index] = rows[index], rows[col]
        pivot_row = rows[col]
        pivot = pivot_row[col]
        for row in rows[col+1:]:
            lead = row[col]
            for j in range(col+1, width+1):
                row[j], remainder = divmod(pivot * row[j] - lead * pivot_row[j], previous_pivot)
                require(remainder == 0, "inexact division during integer elimination")
            row[col] = 0
        previous_pivot = pivot
    require(all(row[-1] == 0 for row in rows[width:]), "degree outside Gram column space")
    # The last pivot is a full-size minor. Use its absolute value as a
    # common denominator to recover and check a rational solution F u = h.
    denominator = abs(previous_pivot)
    numerators = [0] * width
    for i in reversed(range(width)):
        row = rows[i]
        rhs = denominator*row[-1] - sum(row[j]*numerators[j] for j in range(i+1, width))
        numerators[i], remainder = divmod(rhs, row[i])
        require(remainder == 0, "inexact degree witness")
    for row, value in zip(block["factor"], target):
        require(sum(x*y for x, y in zip(row, numerators)) == denominator*value,
                "degree witness misses a flag")
    bound = 972 if block["root"] == 0 else 1464
    require(SCALE*sum(x*x for x in numerators) <= 729*BASE_WEIGHT*bound*denominator**2,
            "degree variance bound failed")
    return width


def flag_tables(blocks):
    tables = {}
    for k in (2, 4, 6):
        l = (8-k)//2
        n = k+l
        size = 1 << math.comb(n, 2)
        tail = tuple(range(k)) + tuple(range(n, 8))
        project = np.array([[induced(x << shift, tail) for x in range(128)]
                            for shift in (0, 7, 14, 21)], dtype=np.int32)
        tables[k] = (np.full(size, -1, np.int32), np.full(size, -1, np.int32), project)
    seen = set()
    offset = 0
    for block in blocks:
        k, root, flags = block["roots"], block["root"], block["flags"]
        require(k in tables and (k, root) not in seen, "invalid or duplicate type")
        seen.add((k, root))
        n = (8+k)//2
        ids, offsets, _ = tables[k]
        orders = [tuple(range(k)) + p for p in permutations(range(k, n))]
        for i, f in enumerate(flags):
            require(0 <= f < len(ids) and induced(f, range(k)) == root, "invalid flag")
            copies = list({induced(f, p) for p in orders})
            require(np.all(ids[copies] == -1), "repeated flag")
            ids[copies] = i
            offsets[copies] = offset
        require(np.all(ids[root::1 << math.comb(k, 2)] >= 0), "missing extension")
        offset += len(flags)*(len(flags)+1)//2
    return list(tables.values())


def local_table(flags, weights):
    require(len(flags) == len(weights) and 1000*min(weights) >= SCALE,
            "a local multiplier is below 1/1000")
    require(2*max(weights) <= 5*SCALE, "a local multiplier is above 5/2")
    table = np.full(1 << 15, -1, dtype=np.int32)
    orders = [(0,) + p for p in permutations(range(1, 6))]
    for i, f in enumerate(flags):
        require(0 <= f < len(table), "invalid six-vertex rooted flag")
        copies = list({induced(f, p) for p in orders})
        require(np.all(table[copies] == -1), "repeated six-vertex flag")
        table[copies] = i
    require(np.all(table >= 0), "missing six-vertex flag")
    # Indexed by 2 * flag + indicator of the triangle on positions 0, 6, 7.
    values = [multiplier * w for w in weights for multiplier in (8, -19)]
    return table, np.array(values, dtype=object)


def weighted_sum(ids, values):
    keys, counts = np.unique(ids, return_counts=True)
    return counts.astype(object) @ values[keys]


def admits_three_parts(h):
    """Recognize a complete join of at most three triangle-free graphs."""
    # Every connected component of the complement must stay in one part.
    remaining = set(range(8))
    cost = 0
    while remaining:
        stack = [remaining.pop()]
        component = []
        while stack:
            v = stack.pop()
            component.append(v)
            neighbours = {u for u in remaining if not h & edge(u, v)}
            remaining.difference_update(neighbours)
            stack.extend(neighbours)
        if any(h & edge(a, b) and h & edge(a, c) and h & edge(b, c)
               for a, b, c in combinations(component, 3)):
            return False
        # A component containing an edge needs a whole part. Two independent
        # components can share a part, since every cross pair is an edge.
        cost += 2 if any(h & edge(a, b) for a, b in combinations(component, 2)) else 1
    return cost <= 6


def check_host(h):
    labelled = np.unique(PERMS[0][h & 127] | PERMS[1][(h >> 7) & 127]
                         | PERMS[2][(h >> 14) & 127] | PERMS[3][h >> 21])
    orbit_size = len(labelled)
    # 756 * scale * orbit_size times the residual on this graph.
    residual = (19*28 - 27*h.bit_count()) * SCALE * orbit_size
    pieces = [(labelled >> shift) & 127 for shift in (0, 7, 14, 21)]
    for ids, offsets, project in FLAG_TABLES:
        first = labelled & (len(ids)-1)
        second = (project[0, pieces[0]] | project[1, pieces[1]]
                  | project[2, pieces[2]] | project[3, pieces[3]])
        use = offsets[first] >= 0
        require(np.array_equal(offsets[first], offsets[second]), "inconsistent root types")
        if np.any(use):
            a, b = ids[first[use]], ids[second[use]]
            hi, lo = np.maximum(a, b), np.minimum(a, b)
            packed = offsets[first[use]] + hi*(hi+1)//2 + lo
            residual -= 756 * weighted_sum(packed, GRAMS)
    flags = LOCAL_IDS[labelled & ((1 << 15)-1)]
    triangle_mask = edge(0, 6) | edge(0, 7) | edge(6, 7)
    hit = (labelled & triangle_mask) == triangle_mask
    residual -= 28 * weighted_sum(2*flags + hit, LOCAL_VALUES)
    require(residual >= 0, f"negative residual on graph mask {h}")
    require(residual == 0 or 3000*residual >= 756*SCALE*orbit_size,
            f"positive residual below 1/3000 on graph mask {h}")
    require((residual == 0) == admits_three_parts(h), f"unexpected equality case on {h}")
    return int(labelled[0]), orbit_size, residual == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path,
                        default=Path(__file__).with_name("certificate.json.gz"))
    can_fork = "fork" in multiprocessing.get_all_start_methods()
    parser.add_argument("--jobs", type=int, default=min(24, os.cpu_count() or 1) if can_fork else 1)
    args = parser.parse_args()
    require(args.jobs >= 1 and (can_fork or args.jobs == 1), "invalid process count")
    with gzip.open(args.certificate, "rt", encoding="utf-8") as f:
        c = json.load(f, parse_float=reject_number, parse_constant=reject_number)
    global BASE_WEIGHT, SCALE, PERMS, GRAMS, FLAG_TABLES, LOCAL_IDS, LOCAL_VALUES
    BASE_WEIGHT, SCALE = c["base_weight"], c["scale"]
    require(c["version"] == 1 and c["order"] == 8 and BASE_WEIGHT > 0 and SCALE > 0,
            "invalid certificate header")
    hosts = c["hosts"]
    require(all(type(h) is int and 0 <= h < 1 << 28 for h in hosts), "invalid host mask")
    degree_blocks = sorted((b for b in c["blocks"] if b["roots"] == 2), key=lambda b: b["root"])
    require([b["root"] for b in degree_blocks] == [0, 1], "missing two-root type")
    ranks = [check_degree_span(b) for b in degree_blocks]
    print(f"VERIFIED centered degree in the two Gram column spaces of ranks {ranks}.", flush=True)
    if args.jobs == 1:
        grams = list(map(gram, c["blocks"]))
    else:
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            grams = pool.map(gram, c["blocks"], 1)
    GRAMS = np.concatenate(grams)
    FLAG_TABLES = flag_tables(c["blocks"])
    LOCAL_IDS, LOCAL_VALUES = local_table(c["local_flags"], c["local_weights"])
    PERMS = permutation_tables()
    print(f"Checking all labellings of {len(hosts)} representatives.", flush=True)
    if args.jobs == 1:
        rows = list(map(check_host, hosts))
    else:
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            rows = pool.map(check_host, hosts, 4)
    count = len({key for key, _, _ in rows})
    labelled = sum(size for _, size, _ in rows)
    require(count == len(rows) and labelled == 1 << 28, "incomplete orbit partition")
    zeros = sum(int(zero) for _, _, zero in rows)
    print(f"VERIFIED {count} classes, {labelled} labelled graphs, "
          f"{zeros} zero and {count-zeros} positive residuals.")


if __name__ == "__main__":
    main()
