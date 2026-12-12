"""Check examples and the integer inequalities in the 54-vertex proof.

Run with Python 3.10 or later. The argument excluding other graphs is in the
accompanying proof. Only the first family is enumerated up to isomorphism.
"""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb


def partitions(n, minimum=3):
    """Cycle lengths of all simple 2-regular graphs of order n."""
    if n == 0:
        yield ()
    for k in range(minimum, n + 1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def cycles(lengths):
    edges = []
    start = 0
    for length in lengths:
        assert length >= 3
        edges.extend((start + i, start + (i + 1) % length) for i in range(length))
        start += length
    return edges


def join_stats(parts):
    nbr = [0] * 54

    def add(i, j):
        assert i != j and not (nbr[i] >> j) & 1
        nbr[i] |= 1 << j
        nbr[j] |= 1 << i

    start = 0
    for size, edges in parts:
        for i in range(start):
            for j in range(start, start + size):
                add(i, j)
        for i, j in edges:
            assert min(i, j) >= 0 and max(i, j) < size
            add(start + i, start + j)
        start += size
    assert start == 54
    degree = [row.bit_count() for row in nbr]
    assert sum(degree) == 2 * 1007 and degree == [38] * 16 + [37] * 38
    triangles = []
    for row in nbr:
        twice = sum((row & col).bit_count() for j, col in enumerate(nbr) if (row >> j) & 1)
        assert twice % 2 == 0
        triangles.append(twice // 2)
    assert triangles[:16] == [399] * 16
    return triangles


def verify_inequalities():
    assert comb(54, 2) * 19 == 27 * 1007
    assert 37 * 54 < 2014 <= 38 * 54
    assert all(d * (54 - d) < 38 * 16 for d in range(39, 54))
    assert 1007 - 16 * 38 == 399 == 38 * 21 // 2
    assert (1007 - 16**2 - 32 * 22) * 2 > 4 * 22 and 16**2 + 32 * 5 > 399
    assert 399 - 16 * 21 == 63 and 63 - (399 - 17 * 21) == 21
    assert 13 * (16 - 12) > 42
    assert [k for k in range(9) if k * (17 - k) <= 42 + 21
            and k * (17 - 2*k) <= 21] == [0, 1]
    assert min(s * (s - 17) // 2 - (s - 16)**2 for s in range(19, 25)) == 10
    assert 15 + 10 > 21
    feasible = []
    for a in range(17, 20):
        b = 38 - a
        x = b * (b - 17) // 2 + b * (a - 17)
        y = a * (a - 17) // 2 + a * (b - 17)
        if max(x, y) <= 63:
            feasible.append((a, b, x, y))
    assert feasible == [(18, 20, 50, 63), (19, 19, 57, 57)]
    print("Integer bounds checked. Part sizes and contributions in H:", feasible)


def verify_constructions():
    all_lengths = list(partitions(19))
    count = 0
    for p, q in combinations_with_replacement(all_lengths, 2):
        t = join_stats([(16, []), (19, cycles(p)), (19, cycles(q))])
        vertices_on_triangles = 3 * (p.count(3) + q.count(3))
        assert Counter(t) == Counter({399: 16, 393: 38 - vertices_on_triangles,
                                      394: vertices_on_triangles})
        count += 1
    assert count == comb(len(all_lengths) + 1, 2)
    print(f"Family 1: {len(all_lengths)} cycle partitions of 19, {count} unordered pairs checked.")
    matching = [(2*i, 2*i+1) for i in range(9)]

    def second(edges):
        return join_stats([(16, []), (18, matching), (20, edges)])

    # A 10-prism, a cubic bipartite circulant, and a disjoint union of five K4's.
    prism = cycles([10, 10]) + [(i, i+10) for i in range(10)]
    bipartite = [(i, 10+(i+j) % 10) for i in range(10) for j in (0, 1, 3)]
    for graph in (prism, bipartite):
        assert second(graph) == [399]*16 + [386]*18 + [399]*20
    cliques = [(p+i, p+j) for p in range(0, 20, 4) for i in range(4) for j in range(i)]
    assert second(cliques) == [399]*16 + [386]*18 + [402]*20
    print("Family 2: two triangle-free cubic examples checked. Five K4's give maximum 402.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O so checks are active.")
    verify_inequalities()
    verify_constructions()

