"""Recover the eight Turán equalities and nine further equalities over the rationals.

Run with Sage's Python. Use --raw-sdp to also run the ordinary single-forbidden
order-six FlagAlgebraToolbox computation without any extra restrictions.
"""
import argparse
from collections import Counter
import gzip
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from sage.all import QQ, ZZ, matrix

from verify import EDGES, HERE, TRIPLES, allowed_turan, image_tables, images

# Rational exposing vector, in units of 1. A mask identifies its least-labelled representative.
WEIGHTS = {0: -13, 19: 20, 1043: -15, 3127: 20, 7294: -20, 11447: 20, 12486: 30,
           32252: 60, 65520: 5, 76983: -44, 77054: 60, 96747: 60, 119623: 20,
           120663: 60, 131056: -20}


def turan_mask(parts):
    return sum(1 << bit for bit, e in enumerate(TRIPLES) if e[-1] < len(parts)
               and allowed_turan(*(parts[i] for i in e)))


def two_tail(code):
    return (code & 3).bit_count() + 3 * ((code >> 2) & 1) + 6 * ((code >> 3) & 1)


def construction_rows(t, root, n):
    rows = set()
    for roots in product(range(3), repeat=t):
        if turan_mask(roots) != root:
            continue
        counts = [0] * n
        for tail in product(range(3), repeat=(6-t)//2):
            code = turan_mask(roots + tail)
            flag = code if t == 0 else (two_tail(code) if t == 2 else code >> 4)
            counts[flag] += 1
        rows.add(tuple(counts))
    return matrix(ZZ, sorted(rows)) if rows else matrix(ZZ, 0, n)


def flag_product(x, t, root):
    if t == 0:
        return x & 1, (x >> 19) & 1
    if t == 2:
        right = ((x >> 4) & 1) | (((x >> 10) & 1) << 1) | (((x >> 16) & 3) << 2)
        return two_tail(x), two_tail(right)
    if x & 15 == root:
        return (x >> 4) & 63, (x >> 10) & 63
    return None


def exposure():
    tables = image_tables()
    base = sorted({min(images(h, tables)) for h in {turan_mask(p) for p in product(range(3), repeat=6)}})
    tight = sorted(set(base).union(WEIGHTS))
    assert all(w >= 0 or h in base for h, w in WEIGHTS.items())
    assert sum(w * (100 - 9 * h.bit_count()) for h, w in WEIGHTS.items()) == 0
    degrees = []
    orbits = {h: images(h, tables) for h in tight}
    for h in tight:
        row = [0] * 8
        for x in orbits[h]:
            row[(x & 7).bit_count() + 4 * ((x >> 3) & 1)] += 9 * ((x >> 16) & 1) - 5
        degrees.append(row)
    assert not any(sum(WEIGHTS.get(h, 0)*row[j] for h, row in zip(tight, degrees)) for j in range(8))
    with gzip.open(HERE / "certificate.json.gz", "rt") as f:
        cert = json.load(f)
    equations = [list(row) for row in degrees]
    ranks = []
    for b in cert["blocks"]:
        t, root, E = b["t"], b["root"], matrix(ZZ, b["E"])
        n = E.nrows()
        construction = construction_rows(t, root, n)
        kernel = construction.right_kernel_matrix().T
        assert (construction * E).is_zero()
        Msum = matrix(ZZ, n, n)
        for h, row in zip(tight, equations):
            counts = Counter(flag_product(x, t, root) for x in orbits[h])
            counts.pop(None, None)
            M = matrix(ZZ, n, n, dict(counts))
            assert M.is_symmetric()
            Msum += WEIGHTS.get(h, 0) * M
            projected = E.T * M * E
            row.extend(projected[i, j] for i in range(E.ncols()) for j in range(i, E.ncols()))
        restricted = kernel.T * Msum * kernel
        piv = list(restricted.change_ring(QQ).pivots())
        if piv:
            C = restricted.matrix_from_columns(piv)
            P = C.matrix_from_rows(piv)
            assert P.is_positive_definite() and C * P.inverse() * C.T == restricted
        else:
            assert restricted.is_zero()
        assert (E.T * Msum * E).is_zero()
        ranks.append((t, root, int(construction.rank()), len(piv)))
    rank = int(matrix(ZZ, equations).rank())
    assert len(base) == 8 and len(tight) == 17 and sum(r[3] for r in ranks) == 14 and rank == 15
    return dict(Turan_hosts=base, additional_hosts=sorted(set(tight)-set(base)),
                ranks_t_root_construction_extra=ranks, equality_rank=rank)


def raw_sdp():
    from sage.algebras.combinatorial_theory import Theory
    with TemporaryDirectory(prefix="h10-raw-six-") as tmp:
        cwd = Path.cwd()
        old_cpu_count = multiprocessing.cpu_count
        try:
            os.chdir(tmp)
            theory = Theory("H10SingleRaw", arity=3, relation_name="edges")
            theory._calcs_dir = lambda: tmp
            theory.no_question()
            theory.printlevel(0)
            multiprocessing.cpu_count = lambda: min(12, os.cpu_count() or 1) + 1
            theory.exclude([theory.pattern(6, edges=EDGES)])
            target = theory(3, edges=[(0, 1, 2)])
            ans = theory.optimize(target, 6, exact=False, construction=[], file="notebook", printlevel=0)
            return dict(order=6, H10_only=len(theory.generate(6)), solver_objective=float(ans["result"]))
        finally:
            multiprocessing.cpu_count = old_cpu_count
            os.chdir(cwd)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw-sdp", action="store_true")
    args = p.parse_args()
    print(json.dumps(exposure()), flush=True)
    if args.raw_sdp:
        print(json.dumps(raw_sdp()), flush=True)
