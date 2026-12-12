"""Verify the OR-04-27 bounds with exact integers. Requires Python 3, NumPy and C++17/OpenMP."""
import argparse
import gzip
import hashlib
import json
import os
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
SIZES = [7, 126, 126] + [81] * 42
OFFSETS = np.cumsum([0] + [n * (n + 1) // 2 for n in SIZES])


def require(condition, message):
    if not condition:
        raise ValueError(message)


def circle_lower_bound():
    arcs = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    targets = {frozenset((p[a], p[b]) for a, b in arcs) for p in permutations(range(4))}
    hits = 0
    for tail in product(range(9), repeat=3):
        sectors = (0, *tail)
        # Offsets within the nine sectors are ranked 0,1,2,3. Only this order matters.
        coords = [5 * sector + rank for rank, sector in enumerate(sectors)]
        edges = frozenset((i, j) for i in range(4) for j in range(4)
                          if 0 < (coords[j] - coords[i]) % 45 < 20)
        hits += edges in targets
    require(hits == 108, "four-point circle count")
    return hits


def load_matrices(path):
    cert = json.loads(gzip.decompress(path.read_bytes()))
    require(cert['format'] == 1, 'certificate format')
    bits, scale = cert['factor_bits'], int(cert['correction_denominator'])
    require(type(bits) is int and 0 <= bits <= 128 and scale > 0, 'factor scaling')
    denominator = (1 << (2 * bits)) * scale
    blocks = [np.zeros(n * (n + 1) // 2, dtype=object) for n in SIZES]
    used = set()
    for block in cert['blocks']:
        index = block['index']
        require(type(index) is int and 0 <= index < len(SIZES) and index not in used, 'block index')
        used.add(index)
        basis = np.array(block['E'], dtype=object)
        factor = np.array(block['L'], dtype=object)
        require(basis.ndim == 2 and basis.shape[0] == SIZES[index], 'basis dimension')
        d = basis.shape[1]
        require(0 < d <= SIZES[index] and factor.shape == (d, d), 'factor dimension')
        require(all(type(v) is int for v in basis.flat) and all(type(v) is int for v in factor.flat),
                'nonintegral matrix entry')
        reserve = int(block['reserve'])
        require(reserve > 0, 'diagonal reserve')
        correction = np.zeros((d, d), dtype=object)
        for i, j, coefficient in block['corrections']:
            require(type(i) is int and type(j) is int and 0 <= i <= j < d, 'correction coordinate')
            correction[i, j] += int(coefficient)
            if i != j:
                correction[j, i] += int(coefficient)
        for i in range(d):
            correction[i, i] += reserve * scale
            require(correction[i, i] > sum(abs(correction[i, j]) for j in range(d) if j != i),
                    'diagonal positivity check')
        v = basis @ factor
        gram = scale * (v @ v.T) + basis @ correction @ basis.T
        blocks[index] = gram[np.tril_indices(SIZES[index])]
    return denominator, np.concatenate(blocks), len(used)


def enumerate_products(tmp, workers):
    exe = tmp / 'products'
    cc = shlex.split(os.environ.get('CXX') or 'g++')
    subprocess.run([*cc, '-O3', '-std=c++17', '-fopenmp', str(HERE / 'products.cpp'), '-o', str(exe)],
                   check=True)
    subprocess.run([str(exe), str(tmp)], check=True, stdout=subprocess.DEVNULL,
                   env={**os.environ, 'OMP_NUM_THREADS': str(workers)})
    hosts = np.loadtxt(tmp / 'hosts.txt', dtype=np.int64)
    cols = np.fromfile(tmp / 'col.bin', dtype=np.int32)
    counts = np.fromfile(tmp / 'val.bin', dtype=np.uint16)
    require(hosts.shape == (21480, 3) and np.all(np.diff(hosts[:, 0]) > 0), 'host catalogue')
    require(np.all((hosts[:, 1] >= 0) & (hosts[:, 1] <= 15)) and np.all(hosts[:, 2] > 0),
            'induced counts')
    require(sum(hosts[:, 2]) == len(cols) == len(counts) and np.all(counts > 0), 'product counts')
    require(np.all((cols >= 0) & (cols < OFFSETS[-1])), 'product coordinates')
    starts = np.cumsum(np.r_[0, hosts[:-1, 2]])
    require(np.all(np.add.reduceat((cols < OFFSETS[1]) * counts, starts) == 720), 'empty-root count')
    return hosts, cols, counts, starts


def check(path, workers, slacks=None):
    hits = circle_lower_bound()
    denominator, packed, num_blocks = load_matrices(path)
    with TemporaryDirectory(prefix='or27-check-') as tmp:
        hosts, cols, counts, starts = enumerate_products(Path(tmp), workers)
        flag_sum = np.add.reduceat(packed[cols] * counts.astype(np.int64), starts)
    numerators = (320 - 144 * hosts[:, 1]).astype(object) * denominator - 3 * flag_sum
    require(min(numerators) >= 0, 'negative exact host slack')
    text = ''.join(f'{s}\n' for s in numerators).encode()
    if slacks is not None:
        slacks.write_bytes(text)
    den = 2160 * denominator
    smallest_positive = min(int(s) for s in numerators if s > 0)
    return dict(lower=str(Fraction(hits, 729)), upper='4/27', gap=0, hosts=len(hosts),
                blocks=num_blocks, tight=int(sum(numerators == 0)), strict=int(sum(numerators > 0)),
                negative=int(sum(numerators < 0)), circle_assignments=729, circle_hits=hits,
                minimum_positive_numerator=str(smallest_positive), slack_denominator=str(den),
                slack_table_sha256=hashlib.sha256(text).hexdigest(),
                certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificate', type=Path, default=HERE / 'certificate.json.gz')
    parser.add_argument('--workers', type=int, default=min(32, os.cpu_count() or 1))
    parser.add_argument('--slacks', type=Path, help='write numerators in increasing ternary host order')
    args = parser.parse_args()
    if args.workers <= 0:
        parser.error('positive worker count required')
    print(json.dumps(check(args.certificate, args.workers, args.slacks), indent=2))
