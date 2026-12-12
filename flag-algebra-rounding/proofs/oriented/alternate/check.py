"""Rebuild the Gram matrices with Sage and check the nauty catalogue by unordered subsets."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

from sage.all import ZZ, identity_matrix, matrix

HERE = Path(__file__).resolve().parent


def matrix_file(path, certificate):
    c = json.loads(gzip.decompress(certificate.read_bytes()))
    scale = ZZ(c['correction_denominator'])
    bits = c['factor_bits']
    if c['format'] != 1 or scale <= 0 or type(bits) is not int or not 0 <= bits <= 128:
        raise ValueError('certificate scale')
    active = set()
    with path.open('w') as f:
        print(scale * 2**(2*bits), len(c['blocks']), file=f)
        for block in c['blocks']:
            k = block['index']
            if k in active or not 0 <= k < 45:
                raise ValueError('block index')
            active.add(k)
            E = matrix(ZZ, block['E'])
            L = matrix(ZZ, block['L'])
            d = L.nrows()
            expected = 7 if k == 0 else 126 if k in (1, 2) else 81
            if (E.nrows(), E.ncols(), L.ncols()) != (expected, d, d) or not 0 < d <= expected:
                raise ValueError('matrix dimensions')
            R = scale * ZZ(block['reserve']) * identity_matrix(ZZ, d)
            for i, j, v in block['corrections']:
                if not 0 <= i <= j < d:
                    raise ValueError('correction')
                R[i,j] += ZZ(v)
                if i != j:
                    R[j,i] += ZZ(v)
            # Work in reduced coordinates and test the small connected principal blocks
            # of this sparse symmetric matrix by an exact positive-definiteness test.
            unseen = set(range(d))
            while unseen:
                group = {unseen.pop()}
                frontier = list(group)
                while frontier:
                    vertex = frontier.pop()
                    adjacent = {j for j in unseen if R[vertex,j]}
                    unseen -= adjacent
                    group |= adjacent
                    frontier.extend(adjacent)
                coords = sorted(group)
                if not R.matrix_from_rows_and_columns(coords, coords).is_positive_definite():
                    raise ValueError('indefinite residual')
            B = scale * L * L.transpose() + R
            Q = E * B * E.transpose()
            print(k, expected, file=f)
            for i in range(expected):
                print(*(Q[i,j] for j in range(i+1)), file=f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificate', type=Path, default=HERE.parent / 'certificate.json.gz')
    parser.add_argument('--workers', type=int, default=min(32,os.cpu_count() or 1))
    parser.add_argument('--slacks', type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('positive worker count required')
    with TemporaryDirectory(prefix='or27-subsets-') as name:
        tmp = Path(name)
        matrix_file(tmp / 'matrices', args.certificate)
        (tmp / 'hosts').write_bytes(gzip.decompress((HERE / 'nauty-six.txt.gz').read_bytes()))
        compile_cmd = [*shlex.split(os.environ.get('CXX') or 'g++'), '-O3', '-std=c++17', '-fopenmp']
        for prefix in (os.environ.get('SAGE_LOCAL'), str(HERE.parents[1] / 'local'), sys.prefix):
            if prefix and (Path(prefix) / 'include/boost/multiprecision/cpp_int.hpp').is_file():
                compile_cmd += ['-I', str(Path(prefix) / 'include')]
                break
        exe = tmp / 'subsets'
        subprocess.run([*compile_cmd, str(HERE / 'subsets.cpp'), '-o', str(exe)], check=True)
        result = subprocess.run([str(exe), str(tmp / 'matrices'), str(tmp / 'hosts'), str(tmp / 'slacks')],
                                env={**os.environ,'OMP_NUM_THREADS':str(args.workers)},
                                check=True, text=True, capture_output=True)
        data = (tmp / 'slacks').read_bytes()
        if args.slacks:
            args.slacks.write_bytes(data)
        print(result.stdout, end='')
        print('slack_table_sha256', hashlib.sha256(data).hexdigest())


if __name__ == '__main__':
    main()
