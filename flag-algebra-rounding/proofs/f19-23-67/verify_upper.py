"""Reconstruct flag products for verify_exact.py."""
if not __debug__:
    raise RuntimeError("Run the verifier without Python's -O or -OO option.")

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import os
import subprocess

import numpy as np
from sage.all import ZZ, matrix

ROOT = Path(__file__).resolve().parent
CASES = list(map(int, json.loads((ROOT / 'targets.json').read_text())))
BLOCKS = json.loads(gzip.decompress((ROOT / 'flags.json.gz').read_bytes()))


def enumerate_products(directory, threads, blocks=BLOCKS):
    description = directory / 'flags'
    with description.open('w') as output:
        print(len(blocks), file=output)
        for b in blocks:
            print(b['t'], b['root'], b['n'], len(b['flag']), file=output)
            print(*b['flag'], file=output)
    with (directory / 'flags.targets').open('w') as output:
        targets = json.loads((ROOT / 'targets.json').read_text())
        for key in CASES:
            pairs = (tuple(sorted(map(int, ij))) for ij in targets[str(key)])
            print(sum(1 << (j*(j-1)//2+i) for i, j in pairs), file=output)
    program = directory / 'enumerate'
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fopenmp',
                    str(ROOT/'enumerate.cpp'),'-o',str(program)],check=True)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    output = directory / 'products.bin'
    subprocess.run([program, description, ROOT / 'hosts.g6', output], check=True, env=env)
    return output
