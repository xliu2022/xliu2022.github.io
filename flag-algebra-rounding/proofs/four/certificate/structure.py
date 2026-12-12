"""Finite checks for stability, reconstruction and the integer part-size bound."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
import subprocess

from sage.all import AA, GF, QQ, NumberField, PolynomialRing, identity_matrix, matrix, vector

VERTICES = tuple(range(8))
EDGES = {tuple(sorted((i, (i + 1) % 8))) for i in VERTICES} | {(0, 4), (1, 5)}
HIGH = (0, 1, 4, 5)
LOW = set(VERTICES) - set(HIGH)
WITNESSES = ("G??CFo", "G??CFc", "G??CFs", "G??EFs", "G??FFs",
             "G?AFvg", "G?AFvk", "G?AFnW", "G?BDro")


def template(i, j):
    return i == j or tuple(sorted((i, j))) in EDGES


def bit(i, j):
    if i > j:
        i, j = j, i
    return j * (j - 1) // 2 + i


def encode(mask):
    return bytes([71] + [63 + sum(((mask >> (i + j)) & 1) << (5 - j) for j in range(6))
                         for i in range(0, 28, 6)])


def decode(line):
    return sum((((line[1 + i // 6] - 63) >> (5 - i % 6)) & 1) << i for i in range(28))


def canonical(labelg, lines):
    return subprocess.check_output([labelg, '-q'], input=b'\n'.join(lines) + b'\n').splitlines()


def replace_by_twin(mask, source, removed):
    result = mask
    for k in VERTICES:
        if k == removed:
            continue
        dest = 1 << bit(k, removed)
        result &= ~dest
        if k != source and mask & (1 << bit(k, source)):
            result |= dest
    return result


def check_distribution_columns(cert, labels, labelg):
    # The two unnormalised columns give the sample weights and their
    # logarithmic derivatives when the ratio of low to high weights varies.
    counts = defaultdict(lambda: [[0, 0, 0], [0, 0, 0]])
    for parts in combinations_with_replacement(VERTICES, 8):
        mask = sum(1 << bit(i, j) for i, j in combinations(VERTICES, 2)
                   if not template(parts[i], parts[j]))
        k = sum(i in LOW for i in parts)
        coeff = factorial(8) // prod(factorial(parts.count(i)) for i in VERTICES)
        coeff *= 2 ** (k // 3)
        counts[mask][0][k % 3] += coeff
        counts[mask][1][k % 3] += k * coeff
    observed = defaultdict(lambda: [[0, 0, 0], [0, 0, 0]])
    for entries, key in zip(counts.values(), canonical(labelg, map(encode, counts))):
        row = observed[labels[key]]
        for j in range(2):
            for k in range(3):
                row[j][k] += entries[j][k]
    assert len(observed) == 249 and set(observed) <= set(cert['sharp'])
    for h, row in zip(cert['sharp'], cert['relations']):
        assert row[:2] == observed[h]


def check_support(cert, labelg):
    graphs = [s.encode('ascii') for s in cert['graphs']]
    labels = {g: i for i, g in enumerate(canonical(labelg, graphs))}
    check_distribution_columns(cert, labels, labelg)
    replacements = {}
    for h in cert['sharp']:
        mask = decode(graphs[h])
        replacements[h] = {replace_by_twin(mask, i, j) for i in VERTICES for j in VERTICES if i != j}
    masks = sorted(set().union(*replacements.values()))
    indices = dict(zip(masks, (labels[g] for g in canonical(labelg, map(encode, masks)))))
    targets = {h: {indices[m] for m in row} for h, row in replacements.items()}
    active = set(cert['sharp'])
    for expected in (503, 397, 397):
        active = {h for h in active if targets[h] <= active}
        assert len(active) == expected

    sharp_row = {h: i for i, h in enumerate(cert['sharp'])}
    witness_ids = [labels[g] for g in canonical(labelg, (w.encode('ascii') for w in WITNESSES))]
    assert set(witness_ids).isdisjoint(active)
    prime = 1000000007
    field = GF(prime)
    r = field(673338835)
    assert r**3 == 2
    rows = []
    for h in witness_ids:
        row = cert['relations'][sharp_row[h]]
        assert row[:2] == [[0, 0, 0], [0, 0, 0]]
        rows.append([a + b*r + c*r*r for a, b, c in row[2:]])
    assert matrix(field, rows).determinant() == 825352678
    print('Twin replacements: 835 -> 503 -> 397; nine-row minor = 825352678 modulo 1000000007.')


def check_anchor():
    def profile(i, roots):
        return tuple(int(not template(i, j)) for j in roots)

    reference = [profile(i, HIGH) for i in VERTICES]
    assert len(set(reference)) == 8
    assert all(sum(s) == (1 if i in HIGH else 3) for i, s in enumerate(reference))
    assert {tuple(sorted((i, j))) for i, j in combinations(HIGH, 2) if not template(i, j)} == {(0, 5), (1, 4)}
    count = 0
    for roots in permutations(VERTICES, 4):
        if any(template(roots[i], roots[j]) != template(HIGH[i], HIGH[j])
               for i, j in combinations(range(4), 2)):
            continue
        count += 1
        assert set(roots) == set(HIGH)
        mapped = [reference.index(profile(i, roots)) for i in VERTICES]
        assert len(set(mapped)) == 8
        assert all((i in HIGH) == (mapped[i] in HIGH) for i in VERTICES)
        assert all(template(i, j) == template(mapped[i], mapped[j]) for i, j in combinations(VERTICES, 2))
    assert count == 8
    print('Rooted reconstruction: eight embeddings of the two-edge matching and eight distinct profiles.')


def check_template_inequalities():
    z = PolynomialRing(QQ, 'z').gen()
    field = NumberField(z**3 - 2, 'r', embedding=AA(2).nth_root(3))
    r = field.gen()
    a = 1 / (4 * (1 + r))
    w = [a if i in HIGH else a*r for i in VERTICES]
    c = (14*r - 11) / 192
    independent = [set(t) for t in combinations(VERTICES, 3)
                   if not any(template(i, j) for i, j in combinations(t, 2))]
    minimizers = set()
    hits = 0
    for mask in range(256):
        P = frozenset(i for i in VERTICES if mask & (1 << i))
        if any(P.isdisjoint(t) for t in independent):
            continue
        hits += 1
        score = sum(w[i]**3 for i in P)
        score += 3 * sum(w[i]*w[j]*(w[i]+w[j]) for i, j in EDGES if i in P and j in P)
        if score == c:
            minimizers.add(P)
        else:
            assert AA(score - c) > 0
    rows = {frozenset(j for j in VERTICES if template(i, j)) for i in VERTICES}
    assert hits == 113 and len(rows) == 8 and minimizers == rows
    mobile = set()
    for i, j in combinations_with_replacement(VERTICES, 2):
        if template(i, j):
            available = [k for k in VERTICES if not template(k, i) and not template(k, j)]
            assert any(not template(k, l) for k, l in combinations(available, 2))
        elif not any(template(i, k) and template(j, k) for k in VERTICES):
            mobile.add((i, j))
    assert mobile == {(i, j) for i in (2, 3) for j in (6, 7)}
    print('Vertex test: 113 hitting sets, exactly eight optimal closed neighbourhoods, four mobile pairs.')

    M = matrix(field, 8, 8)
    unit = identity_matrix(field, 8)
    for i, j in EDGES:
        v = vector(field, unit[i] + unit[j])
        M += (w[i] + w[j])**2 * v.column() * v.row()
    for i in VERTICES:
        M[i, i] -= (sum(i in e for e in EDGES) - 1) * w[i]**2
    for A in (M - unit/100, 3*unit/10 - M):
        assert all(AA(A[:k, :k].determinant()) > 0 for k in range(1, 9))
    print('Integer sizes: both sets of eight Sylvester minors are positive in the real cubic field.')


def verify_structure(cert, labelg):
    check_support(cert, labelg)
    check_anchor()
    check_template_inequalities()
