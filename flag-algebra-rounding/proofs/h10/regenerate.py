"""Build a rational H10 certificate with Sage, SciPy and the Toolbox's CSDP interface.

The input is the ten edges and the integer exposing vector in recover_face.py.
The archived certificate and slack table are not inputs.
"""
import argparse
import gzip
from itertools import product
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np
from scipy import linalg
from sage.all import ZZ, matrix, vector
from csdpy import solve_sdp

from recover_face import WEIGHTS, construction_rows, turan_mask
from verify import EDGES, IDENTIFIED, INDEX, image_tables, images, verify


def catalogue():
    tables = image_tables()
    forbidden = [sum(1 << INDEX[e] for e in edges) for edges in (EDGES, IDENTIFIED)]
    seen = bytearray(1 << 20)
    hosts, labels = [], []
    for h in range(len(seen)):
        if seen[h]:
            continue
        orbit = images(h, tables)
        for x in orbit:
            seen[x] = 1
        if any(any(x & pattern == pattern for x in orbit) for pattern in forbidden):
            continue
        hosts.append(h)
        labels.append(orbit)
    construction = {min(images(turan_mask(p), tables)) for p in product(range(3), repeat=6)}
    tight = np.array([i for i, h in enumerate(hosts) if h in construction or h in WEIGHTS])
    return hosts, np.array(labels, dtype=np.int32), tight


def compressed_blocks(hosts, labels):
    root4 = labels & 15
    marked = (root4 & 1) + ((root4 >> 1) & 1) + ((root4 >> 2) & 1) + 4 * (root4 >> 3)
    excess = 9 * ((labels >> 16) & 1) - 5
    degree = np.column_stack([(excess * (marked == k)).sum(axis=1) for k in range(8)])
    left2 = (labels & 1) + ((labels >> 1) & 1) + 3 * ((labels >> 2) & 1) + 6 * ((labels >> 3) & 1)
    right2 = ((labels >> 4) & 1) + ((labels >> 10) & 1) + 3 * ((labels >> 16) & 1) + 6 * ((labels >> 17) & 1)
    tails = {0: (2, labels & 1, labels >> 19), 2: (12, left2, right2),
             4: (64, (labels >> 4) & 63, (labels >> 10) & 63)}
    exposing = np.array([WEIGHTS.get(h, 0) for h in hosts])
    host_id = np.arange(len(hosts), dtype=np.int32)[:, None]
    blocks = []
    for t, root in [(0, 0), (2, 0), *((4, r) for r in (0, 1, 3, 7, 15))]:
        n, left, right = tails[t]
        ids = (host_id * n + left) * n + right
        used = ids[root4 == root] if t == 4 else ids.ravel()
        counts = np.bincount(used, minlength=len(hosts) * n * n).reshape(len(hosts), n, n)
        E = np.array(construction_rows(t, root, n).right_kernel_matrix().T, dtype=np.int64)
        moments = E.T @ counts.astype(float) @ E
        # Coordinates absent from every allowed six-point graph have no effect.
        active = np.flatnonzero(moments.any(axis=(0, 1)))
        E = E[:, active]
        moments = moments[:, active][:, :, active]
        weighted = np.einsum('h,hij->ij', exposing, moments)
        assert np.array_equal(weighted, np.rint(weighted))
        kernel = matrix(ZZ, weighted.astype(np.int64)).right_kernel_matrix().T
        K = np.array(kernel, dtype=np.int64)
        blocks.append((t, root, E @ K, (K.T @ moments @ K) / 720))
    return degree, blocks


def interior_point(hosts, tight, degree, blocks, tmp):
    shortfall = np.array([5/9 - h.bit_count()/20 for h in hosts])
    R = degree / 6480
    equalities = np.hstack([N[tight].reshape(len(tight), -1) for _, _, _, N in blocks] + [R[tight]])
    rank = np.linalg.matrix_rank(equalities)
    pivots = linalg.qr(equalities.T, pivoting=True, mode='economic')[2][:rank]
    rows = np.setdiff1d(np.arange(len(hosts)), np.setdiff1d(tight, tight[pivots]))
    strict = ~np.isin(rows, tight)
    sizes, locations, coefficients = [], [], []

    def entries(row, block, i, j, value):
        row, block, i, j, value = np.broadcast_arrays(row, block, i, j, value)
        locations.append(np.column_stack((row, block, i, j)).astype(np.int32).ravel())
        coefficients.append(value.astype(float).ravel())

    for b, (_, _, E, N) in enumerate(blocks, 1):
        sizes.append(E.shape[1])
        i, j = np.triu_indices(E.shape[1])
        values = N[rows[:, None], i, j]
        h, k = np.nonzero(values)
        entries(h + 1, b, i[k] + 1, j[k] + 1, values[h, k])

    # A diagonal block gives eight nonnegative degree multipliers plus a surplus
    # for the normalization sum(w) <= 30 used during the numerical search.
    degree_block = len(sizes) + 1
    sizes.append(-9)
    h, k = np.nonzero(R[rows])
    entries(h + 1, degree_block, k + 1, k + 1, R[rows][h, k])
    entries(len(rows) + 1, degree_block, np.arange(1, 10), np.arange(1, 10), 1)
    slack_index = np.arange(1, int(strict.sum()) + 1)
    sizes.append(-len(slack_index))
    entries(np.flatnonzero(strict) + 1, len(sizes), slack_index, slack_index, 1)

    # Maximize a common margin for the reduced Gram blocks and all strict rows.
    shift = sum(np.trace(N[rows], axis1=1, axis2=2) for _, _, _, N in blocks) + strict
    sizes.append(-1)
    entries(np.arange(1, len(rows) + 1), len(sizes), 1, 1, shift)
    entries(0, len(sizes), 1, 1, 1)
    cwd = Path.cwd()
    try:
        os.chdir(tmp)
        Path('param.csdp').write_text('printlevel=0\nmaxiter=120\natytol=1e-9\naxtol=1e-9\nobjtol=1e-9\nperturbobj=0\n')
        solution = solve_sdp(sizes, (shortfall[rows] + shift).tolist() + [30.0],
                             np.concatenate(locations).tolist(), np.concatenate(coefficients).tolist())
    finally:
        os.chdir(cwd)
    X = solution['X']
    margin = X[-1][0] - 1
    if not np.isfinite(margin) or margin <= 0:
        raise ValueError(f'CSDP did not find an interior point (margin {margin})')
    print(f'CSDP margin {margin:.8g}', flush=True)
    grams = []
    for (_, _, E, _), values in zip(blocks, X):
        n = E.shape[1]
        grams.append(np.array(values).reshape(n, n) + margin * np.eye(n))
    return grams, X[len(blocks)][:8]


def rational_rounding(hosts, tight, degree, blocks, grams, weights):
    columns, approximate = [], []
    for (_, _, E, N), gram in zip(blocks, grams):
        i, j = np.triu_indices(E.shape[1])
        columns.append(np.rint(12960 * N[:, i, j] * np.where(i == j, 1, 2)).astype(np.int32))
        approximate.extend(gram[i, j])
    C = np.hstack(columns + [2 * degree])
    rhs = np.array([7200 - 648 * h.bit_count() for h in hosts])
    # The eight marked excesses sum to p(H)-5/9. Doubling the certificate
    # and adding one to each degree weight preserves equality and positivity.
    approximate = 2 * np.array([*approximate, *weights])
    approximate[-8:] += 1
    equations = C[tight]
    rank = np.linalg.matrix_rank(equations)
    independent = linalg.qr(equations.T, pivoting=True, mode='economic')[2][:rank]
    pivots = linalg.qr(equations[independent], pivoting=True, mode='economic')[2][:rank]
    system = matrix(ZZ, equations[np.ix_(independent, pivots)])
    for base in (100, 1000, 10000, 100000, 1000000):
        raw = np.rint(approximate * base).astype(np.int64)
        residual = rhs[tight[independent]] * base - equations[independent] @ raw
        correction = system.solve_right(vector(ZZ, residual.tolist()))
        scale = int(correction.denominator())
        denominator = base * scale
        values = [int(x) * scale for x in raw]
        for pos, delta in zip(pivots, correction):
            values[pos] += int(delta * scale)
        integer_blocks = []
        cursor = 0
        for t, root, E, _ in blocks:
            n = E.shape[1]
            B = [[0] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    B[i][j] = B[j][i] = values[cursor]
                    cursor += 1
            if not matrix(ZZ, B).is_positive_definite():
                break
            integer_blocks.append(dict(t=t, root=root, E=E.tolist(), B=B))
        if len(integer_blocks) != len(blocks) or min(values[-8:]) < 0:
            continue
        # Python integers in this last multiplication avoid machine overflow.
        slack = rhs.astype(object) * denominator - C @ np.array(values, dtype=object)
        if min(slack) >= 0 and not slack[tight].any():
            print(f'rounding grid 1/{base}, exact denominator {denominator}', flush=True)
            return dict(version=1, denominator=denominator, degree_weights=values[-8:], blocks=integer_blocks)
    raise ValueError('no feasible exact rounding at the tested resolutions')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path, help='new .json.gz file for the rebuilt certificate')
    args = p.parse_args()
    if args.output.exists():
        p.error('please choose a new output file')
    with TemporaryDirectory(prefix='h10-rounding-') as tmp:
        hosts, labels, tight = catalogue()
        degree, blocks = compressed_blocks(hosts, labels)
        print(f'{len(hosts)} hosts, {len(tight)} tight rows, blocks {[E.shape[1] for _, _, E, _ in blocks]}', flush=True)
        grams, weights = interior_point(hosts, tight, degree, blocks, tmp)
        cert = rational_rounding(hosts, tight, degree, blocks, grams, weights)
        rebuilt = Path(tmp) / 'certificate.json.gz'
        with rebuilt.open('wb') as out, gzip.GzipFile(filename='', fileobj=out, mode='wb', mtime=0) as gz:
            gz.write(json.dumps(cert, separators=(',', ':')).encode())
        print(json.dumps(verify(certificate_path=rebuilt)), flush=True)
        with rebuilt.open('rb') as inp, args.output.open('xb') as out:
            shutil.copyfileobj(inp, out)


if __name__ == '__main__':
    main()
