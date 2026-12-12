"""Recover the exact circle flag kernels and the 126 additional equality cases with Sage."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import numpy as np
from sage.all import QQ, ZZ, matrix

from verify import HERE, OFFSETS, SIZES, enumerate_products, require


def pairs(n):
    return [(i,j) for j in range(n) for i in range(j)]


def encode(digits):
    return sum(digit * 3**i for i,digit in enumerate(digits))


def digit(h,i,j):
    if i > j:
        return -digit(h,j,i) % 3
    return h // 3**(j*(j-1)//2+i) % 3


def relabel(h,order):
    return encode(digit(h,order[i],order[j]) for i,j in pairs(len(order)))


def small_types(n):
    index, representatives = {}, []
    for h in range(3**len(pairs(n))):
        if h in index:
            continue
        for p in permutations(range(n)):
            index[relabel(h,p)] = len(representatives)
        representatives.append(h)
    return representatives, index


def swap_tails(h):
    return h//9 % 9 + 9*(h % 9) + 81*(-(h//81) % 3)


THREE, THREE_INDEX = small_types(3)
FOUR, FOUR_INDEX = small_types(4)
PAIR_REPS = sorted({min(h, swap_tails(h)) for h in range(243)})
PAIR_INDEX = [PAIR_REPS.index(min(h,swap_tails(h))) for h in range(243)]


def circle_arc(x,y):
    # x, y are (sector, rank of offset within a sector). Tied offsets have measure zero.
    if y[1] < x[1]:
        return -circle_arc(y,x) % 3
    d = (y[0] - x[0]) % 9
    return 1 if d < 4 else 0 if d == 4 else 2


def circle_code(points):
    return encode(circle_arc(points[i],points[j]) for i,j in pairs(len(points)))


def six_weights():
    weights, representatives = Counter(), {}
    for rest in product(range(9), repeat=5):
        h = circle_code(list(zip((0, *rest),range(6))))
        if h not in representatives:
            orbit = {relabel(h,p) for p in permutations(range(6))}
            representative = min(orbit)
            representatives.update((g,representative) for g in orbit)
        weights[representatives[h]] += 1
    require(len(weights) == 80 and sum(weights.values()) == 59049, 'circle six-vertex census')
    return weights


def conditional_vectors():
    vectors = [set() for _ in SIZES]
    row = [0]*7
    for a,b in product(range(9),repeat=2):
        h = circle_code([(0,0),(a,1),(b,2)])
        row[THREE_INDEX[h]] += 1
    vectors[0].add(tuple(row))
    for t in (2,4):
        for sectors in product(range(9),repeat=t-1):
            for order in permutations(range(t)):
                root = list(zip((0,*sectors),(4*i+2 for i in order)))
                h = circle_code(root)
                if t == 2 and h > 1 or t == 4 and h not in FOUR:
                    continue
                b = 1+h if t == 2 else 3+FOUR.index(h)
                for a in range(t+1):
                    left = [[circle_arc(q,(j,4*a)) for q in root] for j in range(9)]
                    if t == 4:
                        row = [0]*81
                        for arcs in left:
                            row[encode(arcs)] += 1
                        vectors[b].add(tuple(row))
                        continue
                    for d in range(a,t+1):
                        right = [[circle_arc(q,(j,4*d+1)) for q in root] for j in range(9)]
                        row = [0]*126
                        for i,j in product(range(9),repeat=2):
                            tail_arc = circle_arc((i,4*a),(j,4*d+1))
                            row[PAIR_INDEX[encode(left[i] + right[j] + [tail_arc])]] += 1
                        vectors[b].add(tuple(row))
    return vectors


def integral_columns(basis):
    rows = []
    for v in basis.rows():
        z = [int(a*v.denominator()) for a in v]
        g = gcd(*z)
        rows.append([a//g for a in z])
    return matrix(ZZ,rows).transpose()


def recover(products):
    hosts, cols, counts, starts = products
    row_of = {int(h): i for i,h in enumerate(hosts[:,0])}
    circle = six_weights()
    density = Fraction(sum(w*int(hosts[row_of[h],1]) for h,w in circle.items()),15*sum(circle.values()))
    require(density == Fraction(4,27), 'six-to-four marginal')
    witness = json.loads((HERE/'face-witness.json').read_text())
    require(set(witness['circle']) == circle.keys(), 'circle support differs')
    weights = dict(witness['weighted_hosts'])
    require(len(weights) == 206 and len(weights.keys() - circle.keys()) == 126, 'witness support')
    require(all(weights[h] > 0 for h in weights.keys() - circle.keys()), 'sign outside circle')
    require(sum(w*(320-144*int(hosts[row_of[h],1])) for h,w in weights.items()) == 0, 'weighted RHS')
    # Twice the symmetric product matrix has integral entries. Each packed host row has unique indices.
    packed = np.zeros(OFFSETS[-1],dtype=object)
    for h,w in weights.items():
        i = row_of[h]
        begin = starts[i]
        end = begin + hosts[i,2]
        packed[cols[begin:end]] += counts[begin:end].astype(object)*w
    reduced = []
    ranks = []
    for b,(n,vectors) in enumerate(zip(SIZES,conditional_vectors())):
        V = matrix(QQ,sorted(vectors)) if vectors else matrix(QQ,0,n)
        E = integral_columns(V.right_kernel_matrix(basis='pivot'))
        S = matrix(ZZ,n,n)
        sub = packed[OFFSETS[b]:OFFSETS[b+1]]
        for i in range(n):
            for j in range(i+1):
                v = ZZ(sub[i*(i+1)//2+j])
                S[i,j] = S[j,i] = (2 if i == j else 1)*v
        G = E.transpose()*S*E
        piv = G.pivots()
        ranks.append(len(piv))
        if piv:
            require(G.matrix_from_rows_and_columns(piv,piv).is_positive_definite(), 'exposing matrix sign')
            B = (G.change_ring(QQ).right_kernel_matrix(basis='pivot')*E.transpose()).echelon_form()
            E = integral_columns(B)
        reduced.append(np.array(E.rows(),dtype=np.int64))
    require(ranks == witness['extra_ranks'], 'kernel ranks')
    return reduced, np.array(sorted(row_of[h] for h in weights)), {
        'circle_hosts':len(circle), 'additional_hosts':len(weights.keys()-circle.keys()),
        'additional_kernel_dimensions':sum(ranks), 'weighted_rhs':0,
        'all_exposing_matrices_positive_semidefinite': True}


if __name__ == '__main__':
    import argparse, os
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=min(32,os.cpu_count() or 1))
    args = parser.parse_args()
    require(args.workers > 0, 'positive worker count required')
    with TemporaryDirectory(prefix='or27-face-') as directory:
        products = enumerate_products(Path(directory),args.workers)
        _, _, report = recover(products)
    print(json.dumps(report,indent=2))
