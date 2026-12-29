"""Verify the GI-05-Paw-isolate certificate using integer arithmetic and a checked host catalogue."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent


def write_input(path):
    with gzip.open(HERE / "flags.json.gz", "rt") as source:
        blocks = json.load(source)
    certificate = json.loads((HERE / "certificate.json").read_text())
    if (certificate["format"] != 1 or certificate["order"] != 8
            or certificate["target"] != "5/32" or len(certificate["reserves"]) != len(blocks)):
        raise ValueError("unexpected certificate format")

    corrections = [[] for _ in blocks]
    for block, row, col, value in certificate["corrections"]:
        if not 0 <= block < len(blocks):
            raise ValueError("unknown block in corrections")
        corrections[block].append((row, col, int(value)))

    with np.load(HERE / "factors.npz", allow_pickle=False) as arrays, path.open("w") as dest:
        print(len(blocks), certificate["factor_bits"], certificate["scale"],
              int(certificate["correction_denominator"]), file=dest)
        for i, block in enumerate(blocks):
            basis, factor = arrays[f"E{i}"], arrays[f"L{i}"]
            n, d = basis.shape
            if (basis.dtype.kind != "i" or factor.dtype.kind != "i" or factor.shape != (d, d)
                    or n != block["n"] or not 0 < d <= n <= 272):
                raise ValueError(f"invalid integer factors for block {i}")
            print(block["t"], block["root"], n, d, certificate["reserves"][i], file=dest)
            print(*block["flag"], file=dest)
            np.savetxt(dest, basis, fmt="%d")
            np.savetxt(dest, factor, fmt="%d")
            print(len(corrections[i]), file=dest)
            for entry in corrections[i]:
                print(*entry, file=dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(32, os.cpu_count() or 1))
    parser.add_argument("--slacks", type=Path, help="optional output of exact host slack numerators")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    with tempfile.TemporaryDirectory(prefix="paw-i-check-") as name:
        tmp = Path(name)
        data = tmp / "integer-input.txt"
        write_input(data)
        compiler = shlex.split(os.environ.get("CXX") or "g++")
        options = [*compiler, "-O3", "-std=c++17", "-fopenmp"]
        if not compiler or not shutil.which(compiler[0]):
            raise SystemExit(f"C++ compiler unavailable: {compiler}")
        exe = tmp / "verify"
        subprocess.run([*options, str(HERE / "verify.cpp"), "-o", str(exe), "-lgmp"], check=True)
        cmd = [str(exe), str(data), str(HERE / "hosts.g6")]
        if args.slacks:
            cmd.append(str(args.slacks))
        subprocess.run(cmd, check=True, env={**os.environ, "OMP_NUM_THREADS": str(args.workers)})


if __name__ == "__main__":
    main()
