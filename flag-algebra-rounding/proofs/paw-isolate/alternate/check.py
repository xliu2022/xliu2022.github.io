"""Rebuild the rational matrices over Python integers and count every ordered eight-point sample."""
import argparse
from collections import defaultdict
import gzip
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

import numpy as np

def positive_definite(A):
    """Sylvester's criterion via fraction-free elimination."""
    a = A.copy()
    previous = 1
    for i in range(len(a)):
        pivot = a[i, i]
        if pivot <= 0:
            return False
        tail = a[i+1:, i+1:]
        b = pivot * tail - np.outer(a[i+1:, i], a[i, i+1:])
        if (b % previous).any():
            raise ArithmeticError("nonintegral Bareiss step")
        tail[:] = b // previous
        previous = pivot
    return True



DATA = Path(__file__).resolve().parents[1]


def write_grams(path):
    with gzip.open(DATA / "flags.json.gz", "rt") as stream:
        blocks = json.load(stream)
    info = json.loads((DATA / "certificate.json").read_text())
    common = int(info["correction_denominator"])
    unit = common * (info["scale"] << info["factor_bits"]) ** 2
    if common <= 0 or unit <= 0 or info["target"] != "5/32" or info["order"] != 8:
        raise ValueError("invalid normalization")
    changes = defaultdict(dict)
    for b, i, j, value in info["corrections"]:
        if not (0 <= b < len(blocks) and 0 <= i <= j) or (i, j) in changes[b]:
            raise ValueError("invalid correction")
        changes[b][i, j] = int(value)

    with np.load(DATA / "factors.npz", allow_pickle=False) as arrays, path.open("w") as dest:
        print(unit, len(blocks), file=dest)
        for b, block in enumerate(blocks):
            E, L = (arrays[f"{name}{b}"].astype(object) for name in ("E", "L"))
            n, d = E.shape
            if n != block["n"] or L.shape != (d, d):
                raise ValueError("invalid matrix dimensions")
            reserve = common * int(info["reserves"][b])
            R = np.eye(d, dtype=object) * reserve
            if reserve <= 0:
                raise ValueError("non-positive reserve")
            support = set()
            for (i, j), value in changes[b].items():
                R[i, j] += value
                if i != j:
                    R[j, i] += value
                support.update((i, j))
            # Outside the correction coordinates R is a positive multiple of I.
            indices = sorted(support)
            if indices and not positive_definite(R[np.ix_(indices, indices)]):
                raise ValueError(f"correction is not positive definite in block {b}")
            X = E @ L
            gram = common * (X @ X.T) + E @ R @ E.T
            print(block["t"], block["root"], n, len(block["flag"]), file=dest)
            print(*block["flag"], file=dest)
            for i in range(n):
                print(*(gram[i, j] for j in range(i + 1)), file=dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(24, os.cpu_count() or 1))
    parser.add_argument("--slacks", type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    with tempfile.TemporaryDirectory(prefix="paw-i-all-orders-") as name:
        tmp = Path(name)
        grams = tmp / "grams"
        write_grams(grams)
        compiler = shlex.split(os.environ.get("CXX") or "g++")
        options = ["-O3", "-march=native", "-std=c++17", "-fopenmp"]
        exe = tmp / "permutations"
        subprocess.run([*compiler, *options, str(DATA / "alternate/permutations.cpp"),
                        "-o", str(exe), "-lgmp"], check=True)
        cmd = [str(exe), str(grams), str(DATA / "hosts.g6")]
        if args.slacks:
            cmd.append(str(args.slacks))
        subprocess.run(cmd, check=True, env={**os.environ, "OMP_NUM_THREADS": str(args.workers)})


if __name__ == "__main__":
    main()
