"""Rebuild the six density certificates and check all stability computations."""
import argparse
import gzip
import hashlib
import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from face import ROOT, DENSITY, face_rank
from products import CASES, generate
from verify_exact import check as verify_density
from quasirandom import check_split
from structure import check_template


def check_f41(work, threads):
    folder = DENSITY/'F41-exact'
    reference = gzip.decompress((folder/'slacks.txt.gz').read_bytes())
    report = json.loads((folder/'report.json').read_text())
    assert hashlib.sha256(reference).hexdigest() == report['slacks_sha256']
    for i, checker in enumerate([folder/'verify.py', folder/'alternate/check.py']):
        out = work/f'f41_slacks_{i}.txt'
        subprocess.run([sys.executable, str(checker), '--workers', str(threads), '--slacks', str(out)], check=True)
        assert out.read_bytes() == reference
    return dict(tight=report['tight'], strict=report['strict'], sha256=report['slacks_sha256'])


def check_case(k):
    if k == 41:
        density_result = check_f41(work, args.threads)
    else:
        density_result = verify_density(k, work, matrices, targets[CASES.index(k)])
        assert density_result == previous[k]
        density_result = {key: density_result[key] for key in ('tight','strict','correction_rank','gap')}
    face = face_rank(k, matrices)
    assert density_result['tight'] == face['support']
    if k in (9,41,42):
        return dict(case=k, density=density_result, eight_point_rank=face, deterministic=check_template(k,work))
    return dict(case=k, density=density_result, eight_point_rank=face, split=check_split(k))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=16, help='OpenMP threads for the common enumeration and F41 checker')
    parser.add_argument('--jobs', type=int, default=3, help='concurrent cases on Linux')
    parser.add_argument('--output', type=Path, help='save the rebuilt report')
    args = parser.parse_args()
    if min(args.threads, args.jobs) < 1:
        parser.error('positive thread and job counts required')
    previous = {row['case']: row for row in json.loads((DENSITY/'verified_exact.json').read_text())}
    with TemporaryDirectory(prefix='six-stability-check-') as name:
        work = Path(name)
        matrices, targets = generate(work, args.threads)
        subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'extensions.cpp'),'-o',str(work/'extensions')],check=True)
        with ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context('fork')) as pool:
            result = list(pool.map(check_case, (9,11,20,41,42,57)))
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print('Verified all six eight-point distributions, three perfect-stability templates, and three split graphons.')
