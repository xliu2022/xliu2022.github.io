"""Build the balanced example and the finite counterexamples, and count triangles.

Run python3 verify.py for the balanced example, the two endpoints and an interior parameter.
Run python3 verify.py k j for a particular member, where k >= 1 and 0 <= j <= k.
Only the Python 3.10+ standard library is needed.
"""

import argparse
from fractions import Fraction
from itertools import combinations, islice
from math import comb


def build(sizes, internal_degrees):
    n = sum(sizes)
    all_vertices = (1 << n) - 1
    neighbours = [0]*n
    start = 0
    for size, degree in zip(sizes, internal_degrees):
        outside = all_vertices ^ (((1 << size) - 1) << start)
        neighbours[start:start+size] = [outside]*size
        half = size//2
        for i in range(half):
            x = start+i
            for shift in range(degree):
                y = start + half + (i+shift) % half
                neighbours[x] |= 1 << y
                neighbours[y] |= 1 << x
        start += size
    return neighbours


def count(neighbours):
    degrees = [row.bit_count() for row in neighbours]
    twice_triangles = [0]*len(neighbours)
    for x, row in enumerate(neighbours):
        # For each edge x < y, every common neighbour gives one triangle at x
        # and at y. Each triangle is counted twice at each of its vertices.
        later = row & (-1 << (x+1))
        while later:
            bit = later & -later
            y = bit.bit_length()-1
            common = (row & neighbours[y]).bit_count()
            twice_triangles[x] += common
            twice_triangles[y] += common
            later ^= bit
    if any(t % 2 for t in twice_triangles):
        raise ValueError("odd doubled triangle count")
    return sum(degrees)//2, [t//2 for t in twice_triangles]


def check_balanced():
    n = 54
    neighbours = build((18, 18, 18), (2, 2, 2))
    edges, triangles = count(neighbours)
    degrees = [row.bit_count() for row in neighbours]
    if (edges, set(degrees), set(triangles)) != (1026, {38}, {432}):
        raise ValueError("unexpected balanced graph counts")
    # Hyperedges through the new vertex contribute the link degrees. Enumerate
    # all remaining hyperedges, which are precisely the non-triangles.
    old_degrees = degrees.copy()
    for a, b, c in combinations(range(n), 3):
        if neighbours[a] & (1 << b) and (neighbours[a] & neighbours[b]) & (1 << c):
            continue
        old_degrees[a] += 1
        old_degrees[b] += 1
        old_degrees[c] += 1
    if set(old_degrees) != {984}:
        raise ValueError("unexpected hypergraph degrees")
    print("The balanced graph has 54 vertices, 1026 edges and 432 triangles at each vertex.")
    print("The hypergraph has degree 1026 at x and 984 at every other vertex.")


def check_finite_threshold(k):
    n, size = 54*k, 18*k
    graph = build((size, size, size), (2*k, 2*k, 2*k))
    quota, extra = divmod(19*k, 3)
    for i in range(3):
        vertices = range(i*size, (i+1)*size)
        internal = ((a, b) for a, b in combinations(vertices, 2) if graph[a] & (1 << b))
        for a, b in islice(internal, quota + (i < extra)):
            graph[a] ^= 1 << b
            graph[b] ^= 1 << a
    edges, triangles = count(graph)
    if 27*edges != 19*comb(n, 2) or max(triangles) != 4*n*n//27 - (38*k)//3:
        raise ValueError("unexpected counts at the finite binomial threshold")
    print(f"At the binomial threshold n={n} has {edges} edges and maximum triangle-degree "
          f"{max(triangles)}.")


def check_five_cycle_example():
    graph = build((36, 36, 36), (4, 4, 4))
    outside = ((1 << 108) - 1) ^ ((1 << 36) - 1)
    # Replace the first interior by the two-fold blow-up of C5 and a disjoint
    # 4-regular bipartite graph on 26 vertices.
    for v in range(10):
        interior = sum(1 << u for u in range(10) if (u//2 - v//2) % 5 in (1, 4))
        graph[v] = outside | interior
    for i, row in enumerate(build((26,), (4,))):
        graph[10+i] = outside | (row << 10)
    edges, triangles = count(graph)
    cycle = [0, 2, 4, 6, 8]
    for i, j in combinations(range(5), 2):
        if bool(graph[cycle[i]] & (1 << cycle[j])) != (j-i in (1, 4)):
            raise ValueError("incorrect induced five-cycle")
    if edges != 4104 or set(triangles) != {1728}:
        raise ValueError("unexpected equality counts in the five-cycle example")
    print("The 108-vertex equality example has 4104 edges, 1728 triangles at each vertex "
          "and an induced five-cycle.")


def check(k, j):
    n = 432*k
    graph = build((192*k, 120*k, 120*k), (60*k + 7*j, 4*j, 4*j))
    edges, triangles = count(graph)
    expected_edges = 66240*k*k + 1152*k*j
    expected_triangles = 28800*k*k + 2160*k*j
    if edges != expected_edges or set(triangles) != {expected_triangles}:
        raise ValueError(f"unexpected counts for k={k}, j={j}")
    p = Fraction(2*edges, n*n)
    q = Fraction(2*max(triangles), n*n)
    gap = 2*p - Fraction(10, 9) - q
    if gap != Fraction(j, 648*k):
        raise ValueError("unexpected gap from the conjectured line")
    print(f"k={k}, j={j}, n={n}, edges={edges}, triangles at every vertex={triangles[0]}")
    print(f"  2e/n^2={p}, 2t/n^2={q}, gap from conjectured line={gap}")
    print(f"  e/binom(n,2)={Fraction(edges, comb(n, 2))}, "
          f"t/binom(n-1,2)={Fraction(max(triangles), comb(n-1, 2))}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k", nargs="?", type=int)
    parser.add_argument("j", nargs="?", type=int)
    args = parser.parse_args()
    if args.k is None and args.j is None:
        check_balanced()
        check_five_cycle_example()
        for k in (1, 2, 3):
            check_finite_threshold(k)
        for k, j in ((1, 0), (2, 1), (1, 1), (2, 2)):
            check(k, j)
    elif args.k is None or args.j is None or not (args.k >= 1 and 0 <= args.j <= args.k):
        parser.error("supply integers k >= 1 and 0 <= j <= k")
    else:
        check(args.k, args.j)


if __name__ == "__main__":
    main()
