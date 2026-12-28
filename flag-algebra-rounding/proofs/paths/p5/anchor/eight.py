"""One representative per isomorphism class of simple graphs on 8 vertices."""
from itertools import permutations, product


def _canonical(adj):
    # Order vertices by invariant colour (degree, sorted neighbour degrees).
    # Isomorphic graphs have the very same set of encodings over all orders
    # respecting the colours. Conversely, a shared encoding is an isomorphism.
    degrees = [row.bit_count() for row in adj]
    classes = {}
    for v, row in enumerate(adj):
        colour = (degrees[v], tuple(sorted(d for i, d in enumerate(degrees)
                                           if row & (1 << i))))
        classes.setdefault(colour, []).append(v)
    best = 1 << 28
    for blocks in product(*(permutations(classes[c]) for c in sorted(classes))):
        order = sum(blocks, ())
        code = 0
        for j, v in enumerate(order):
            row = adj[v]
            shift = j * (j - 1) // 2
            for i in range(j):
                if row & (1 << order[i]):
                    code |= 1 << (shift + i)
        best = min(best, code)
    return best


def graphs8():
    """Return sorted edge masks. Edge i<j is bit j*(j-1)//2+i."""
    graphs = [0]  # one vertex
    for n in range(1, 8):
        # Every (n+1)-vertex graph can be obtained by deleting a vertex of
        # maximum degree, then restoring its neighbourhood in the n-vertex
        # representative. Only keep extensions where this vertex is maximal.
        new = set()
        for g in graphs:
            rows = [0] * n
            for j in range(n):
                for i in range(j):
                    if g & (1 << (j * (j - 1) // 2 + i)):
                        rows[i] |= 1 << j
                        rows[j] |= 1 << i
            degrees = [r.bit_count() for r in rows]
            d = max(degrees)
            peaks = sum(1 << v for v in range(n) if degrees[v] == d)
            for mask in range(1 << n):
                # Old maximum-degree vertices gain one iff adjacent to n.
                if mask.bit_count() < d + bool(mask & peaks):
                    continue
                adj = [r | (1 << n) if mask & (1 << v) else r
                       for v, r in enumerate(rows)]
                new.add(_canonical(adj + [mask]))
        graphs = sorted(new)
        assert len(graphs) == (1, 2, 4, 11, 34, 156, 1044, 12346)[n]
    return graphs


if __name__ == "__main__":
    print(len(graphs8()))
