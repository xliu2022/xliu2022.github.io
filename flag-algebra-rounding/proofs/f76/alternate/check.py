"""Independently check the F76 certificate using Sage and all 8! orders of each host."""
import argparse
from collections import defaultdict
import gzip
import json
from math import isqrt
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

import numpy as np
from sage.all import AA, QuadraticField, ZZ, matrix


DATA = Path(__file__).resolve().parents[1]


def sign(a, b):
    """Bracket the positive sqrt(10) by rationals until the sign is decided."""
    if b == 0:
        return (a > 0) - (a < 0)
    bits = 64
    while True:
        scale = 1 << bits
        lower = isqrt(10 * scale * scale)
        end = a * scale + b * lower
        if min(end, end + b) >= 0:
            return 1
        if max(end, end + b) <= 0:
            return -1
        bits *= 2


def write_grams(path):
    with gzip.open(DATA / "flags.json.gz", "rt") as stream:
        blocks = json.load(stream)
    info = json.loads((DATA / "certificate.json").read_text())
    common = int(info["correction_denominator"])
    unit = common * (info["scale"] << info["factor_bits"]) ** 2
    if (common <= 0 or unit <= 0 or info["target"] != ["-280", "100", "243"]
            or info["radicand"] != 10 or info["order"] != 8):
        raise ValueError("invalid normalization")
    changes = defaultdict(dict)
    for b, i, j, a, e in info["corrections"]:
        if not (0 <= b < len(blocks) and 0 <= i <= j) or (i, j) in changes[b]:
            raise ValueError("invalid correction")
        changes[b][i, j] = (int(a), int(e))
    field = QuadraticField(10, "s", embedding=AA(10).sqrt())
    with np.load(DATA / "factors.npz", allow_pickle=False) as arrays, path.open("w") as dest:
        print(unit, len(blocks), file=dest)
        for b, block in enumerate(blocks):
            E, F, L = (matrix(ZZ, arrays[f"{name}{b}"]) for name in ("E", "F", "L"))
            n, d = E.dimensions()
            if F.dimensions() != (n, d) or n != block["n"] or L.dimensions() != (d, d):
                raise ValueError("invalid matrix dimensions")
            reserve = common * int(info["reserves"][b])
            if reserve <= 0:
                raise ValueError("non-positive reserve")
            R = matrix.identity(ZZ, d) * reserve
            S = matrix(ZZ, d, d)
            support = set()
            for (i, j), (a, e) in changes[b].items():
                R[i, j] += a
                S[i, j] += e
                if i != j:
                    R[j, i] += a
                    S[j, i] += e
                support.update((i, j))
            if support:
                # Sylvester's criterion in the real embedding with positive sqrt(10).
                ix = sorted(support)
                T = (R.matrix_from_rows_and_columns(ix, ix).change_ring(field)
                     + field.gen() * S.matrix_from_rows_and_columns(ix, ix).change_ring(field))
                for k in range(1, len(ix)+1):
                    if AA(T[:k, :k].det()) <= 0:
                        raise ValueError(f"nonpositive minor of order {k} in block {b}")
            R += common * L * L.T
            even = E*R + 10*F*S
            odd = F*R + E*S
            gram0 = even*E.T + 10*odd*F.T
            gram1 = even*F.T + odd*E.T
            if not gram0.is_symmetric() or not gram1.is_symmetric():
                raise ValueError("asymmetric Gram matrix")
            print(block["t"], block["root"], n, len(block["flag"]), file=dest)
            print(*block["flag"], file=dest)
            for i in range(n):
                print(*(entry for j in range(i+1) for entry in (gram0[i,j], gram1[i,j])), file=dest)


def verify_slacks(path):
    minimum = None
    tight = 0
    hosts = (DATA / "hosts.g6").read_text().splitlines()
    rows = path.read_text().splitlines()
    if len(rows) != len(hosts):
        raise ValueError("wrong slack count")
    for host, row in zip(hosts, rows):
        name, first, second = row.split()
        a, b = int(first), int(second)
        if name != host or sign(a, b) < 0:
            raise ValueError("wrong host or negative slack")
        if a == b == 0:
            tight += 1
        elif minimum is None or sign(a-minimum[0], b-minimum[1]) < 0:
            minimum = a, b
    if len(hosts) != 12346 or tight != 53:
        raise ValueError("unexpected equality count")
    print(f"tight {tight}\nstrict {len(rows)-tight}\nminimum_positive_numerator", *minimum)
    print("upper (-280+100*sqrt(10))/243")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 1))
    parser.add_argument("--slacks", type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    with tempfile.TemporaryDirectory(prefix="f76-all-orders-") as name:
        tmp = Path(name)
        grams = tmp / "grams"
        write_grams(grams)
        compiler = shlex.split(os.environ.get("CXX") or "g++")
        options = ["-O3", "-march=native", "-std=c++17", "-fopenmp"]
        for prefix in (os.environ.get("SAGE_LOCAL"), sys.prefix, str(DATA.parent / "local")):
            if prefix and (Path(prefix) / "include/boost/multiprecision/cpp_int.hpp").is_file():
                options += ["-I", str(Path(prefix) / "include")]
                break
        exe = tmp / "permutations"
        subprocess.run([*compiler, *options, str(DATA / "alternate/permutations.cpp"), "-o", str(exe)],
                       check=True)
        result = args.slacks or (tmp / "slacks")
        subprocess.run([str(exe), str(grams), str(DATA / "hosts.g6"), str(result)], check=True,
                       env={**os.environ, "OMP_NUM_THREADS": str(args.workers)})
        verify_slacks(result)


if __name__ == "__main__":
    main()
