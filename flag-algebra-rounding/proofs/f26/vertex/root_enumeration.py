"""Rebuild the five-tail polynomial from the arm lengths of the six-point tree."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
LABELS = tuple(combinations(range(5), 2))
BASE = [[int(set(a).isdisjoint(b)) for b in LABELS] for a in LABELS]


def edge(i, j):
    return 1 << (j * (j - 1) // 2 + i)


def target(mask):
    if mask.bit_count() != 5:
        return False
    nbr = [set() for _ in range(6)]
    for i, j in combinations(range(6), 2):
        if mask & edge(i, j):
            nbr[i].add(j)
            nbr[j].add(i)
    degrees = [len(s) for s in nbr]
    if sorted(degrees) != [1, 1, 1, 2, 2, 3]:
        return False
    arms = nbr[degrees.index(3)]
    return sorted(degrees[i] for i in arms) == [1, 2, 2] and all(
        any(degrees[j] == 1 for j in nbr[i]) for i in arms if degrees[i] == 2
    )


def rebuild():
    hits = [target(i) for i in range(1 << 15)]
    assert sum(hits) == 360
    pol = {}
    hist = Counter()
    unique_sets = Counter()
    tails = {}
    for cols in combinations_with_replacement(range(10), 5):
        n = tuple(cols.count(i) for i in range(10))
        transverse = int(max(n) == 1)
        variants = [0]
        for i, j in combinations(range(5), 2):
            if cols[i] == cols[j]:
                variants += [m | edge(i, j) for m in variants]
            elif BASE[cols[i]][cols[j]]:
                variants = [m | edge(i, j) for m in variants]
        choices = [b for b in range(32) if any(hits[m | (b << 10)] for m in variants)]
        if not choices:
            continue
        if transverse:
            tails[cols] = set(choices)
        hist[transverse] += len(choices)
        unique_sets[transverse] += 1
        multiplier = factorial(5) // prod(factorial(z) for z in n)
        for mask in choices:
            k = tuple(sum((mask >> j) & 1 for j in range(5) if cols[j] == i) for i in range(10))
            pol[n+k] = pol.get(n+k, 0) + multiplier
    standard = {sum(BASE[i][j] << j for j in range(10)) | (own << i) for i in range(10) for own in (0, 1)}
    masks, peaks = Counter(), Counter()
    for b in range(1024):
        d = min((v ^ b).bit_count() for v in standard)
        c = sum(sum(((b >> col) & 1) << j for j, col in enumerate(cols)) in patterns
                for cols, patterns in tails.items())
        masks[d] += 1
        peaks[d] = max(peaks[d], c)
    existing = {}
    for row in (HERE.parent / 'local/F26-root.tsv').read_text().splitlines():
        r = tuple(map(int, row.split()))
        if r[20]:
            existing[r[:20]] = r[20]
    assert existing == pol and (hist[1],hist[0],unique_sets[1],unique_sets[0]) == (420,2650,210,520)
    assert list(sorted(masks.items())) == list(enumerate((20,180,480,268,65,10,1)))
    assert [peaks[i] for i in range(7)] == [36,24,24,24,6,0,0]
    support = []
    for i, j in combinations(range(10), 2):
        distinguish = [k for k in range(10) if k not in (i,j) and BASE[i][k] != BASE[j][k]]
        coef = [int(k in distinguish) + 2*(k==i) - 2*(k==j) for k in range(10)]
        norm = sum(v*v for v in coef) - Fraction(sum(coef)**2,10)
        assert len(distinguish) == 4 and norm == Fraction(52,5)
        support.append([i,j,distinguish])
    # Compare rational squares in the assignment lemma; a minimizer exists on an atomless extension.
    assert (Fraction(2,5)-2*Fraction(1589,10000))**2 > Fraction(52,5)*Fraction(647,10**6)
    report = dict(signatures=[(d,masks[d],peaks[d]) for d in range(7)], distinct=[210,420],
                  repeated=[520,2650], combined_terms=len(pol), projected_squared_norm='52/5', pairs=support)
    return report, [[list(key[:10]),list(key[10:]),c] for key,c in sorted(pol.items())]


if __name__ == '__main__':
    report, pol = rebuild()
    (HERE/'enumeration.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'root-polynomial.json').write_text(json.dumps(pol,separators=(',',':'))+'\n')
    print({k:v for k,v in report.items() if k!='pairs'})
