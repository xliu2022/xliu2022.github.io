"""Verify the F74 certificate for the balanced iterated 3 by 3 rook graph.

Run with Python 3.10+, NumPy and a C++17 compiler supporting OpenMP and
signed 128-bit integers. All intermediate files go in a temporary directory.
"""
import argparse
from fractions import Fraction as Q
import gzip
import hashlib
from itertools import combinations, permutations
import json
from math import factorial
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Run without Python optimization flags")
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
SRC, CERT, LOCAL, SEED = (ROOT / s for s in ("source", "certificates", "local", "seed"))
sys.path.insert(0, str(LOCAL))
from root_polynomials import upper_sqrt
import check_grid

L = Q(360, 7381)
EPS = Q(1, 20000)
DELTA = Q(13, 200)


def read(path):
    return json.loads(path.read_text())


def bit(i, j):
    a, b = sorted((i, j))
    return b*(b-1)//2 + a


def definitions():
    edges = read(SRC / "targets.json")["74"]
    assert edges == ["01", "03", "04", "12", "13", "35", "45"]
    pairs = [tuple(map(int, e)) for e in edges]
    orbit = {sum(1 << bit(p[i], p[j]) for i, j in pairs) for p in permutations(range(6))}
    assert len(orbit) == 360
    for k in range(2, 6):
        for block in combinations(range(6), k):
            assert any(0 < sum(tuple(sorted((i, j))) in pairs for j in block) < k
                       for i in set(range(6)) - set(block))
    B = [[int(i != j and (i//3 == j//3 or i%3 == j%3)) for j in range(9)] for i in range(9)]
    assert (SRC / "base74.txt").read_text().splitlines() == ["9"] + ["".join(map(str, row)) for row in B]
    for i, j in combinations(range(9), 2):
        assert sum(B[i][k] != B[j][k] for k in set(range(9)) - {i, j}) == 4

    def induced(vertices):
        return sum(B[vertices[i]][vertices[j]] << bit(i, j) for i, j in combinations(range(6), 2))

    copies = [s for s in combinations(range(9), 6) if induced(s) in orbit]
    assert copies == [tuple(map(int, s.split())) for s in (SRC / "sets74.tsv").read_text().splitlines()]
    assert len(copies) == 36 and Q(factorial(6)*len(copies), 9**6-9) == L
    emb = [0, 2, 8, 1, 3, 4]
    mask = sum(1 << bit(i, j) for i, j in pairs)
    assert induced(emb) == mask
    assert read(CERT / "designs.json")["74"] == dict(
        f=74, n=9, degree=4, edge_count=18, sets=len(copies), automorphisms=2,
        base_embedding=emb, prime=True, L=str(L))
    print("PASS 36 copies, two labellings each, no nontrivial module, density", L, flush=True)
    return mask


def run(*args, capture=False):
    return subprocess.run(list(map(str, args)), check=True, cwd=ROOT,
                          stdout=subprocess.PIPE if capture else None).stdout


def compile_checker(tmp, source):
    exe = tmp / source.stem
    compiler = shlex.split(os.environ.get("CXX", "g++"))
    run(*compiler, "-std=c++17", "-O3", "-fopenmp", "-ftrapv", source, "-o", exe)
    return exe


def check_seed(tmp, mask):
    import numpy as np

    folder = CERT / "seed74"
    hosts = (SRC / "hosts.g6").read_text().splitlines()
    assert len(hosts) == len(set(hosts)) == 12346
    table = SEED / "F74-kernel.txt"
    run(compile_checker(tmp, SEED / "independent_kernels.cpp"), 74, SRC / "hosts.g6", table, SRC / "base74.txt")
    rows = [row.split() for row in table.read_text().splitlines()]
    assert [row[0] for row in rows] == hosts
    flags = json.loads(gzip.decompress((SRC / "flags.json.gz").read_bytes()))
    assert len(flags) == 170
    path = tmp / "flags"
    with path.open("w") as out:
        print(len(flags), file=out)
        for block in flags:
            t, root, n, labels = (block[k] for k in ("t", "root", "n", "flag"))
            assert t in (0, 2, 4, 6)
            q = (8-t)//2
            assert len(labels) == 1 << (t*q + q*(q-1)//2)
            # Within a flag the non-roots can be permuted arbitrarily.
            for i in range(t, t+q-1):
                p = list(range(t+q))
                p[i], p[i+1] = p[i+1], p[i]
                wires = [bit(p[a], p[b])-t*(t-1)//2 for b in range(t, t+q) for a in range(b)]
                for m, lab in enumerate(labels):
                    assert labels[sum(((m >> k) & 1) << w for k, w in enumerate(wires))] == lab
            print(t, root, n, len(labels), *labels, file=out)
    (tmp / "flags.targets").write_text(str(mask) + "\n")
    for kind in ("permutation", "rooted"):
        run(compile_checker(tmp, SEED / ("products_" + kind + ".cpp")), path, SRC / "hosts.g6", tmp / kind)
    # The first program checks the catalogue by orbit-stabilizer. Compare all
    # nonzero product multiplicities with the second enumeration before scoring.
    one = np.memmap(tmp / "permutation", dtype=np.uint32, mode="r")
    two = np.memmap(tmp / "rooted", dtype=np.int32, mode="r")
    meta = read(folder / "model.json")
    assert (meta["case"], meta["mode"], meta["bits"], Q(meta["gamma"])) == (74, "full", 46, 1)
    m, rho = Q(meta["m"]), Q(meta["rho"])
    assert m >= 0
    blocks = []
    with np.load(folder / "factors.npz", allow_pickle=False) as factors:
        assert set(factors.files) == {f"B{i}" for i in range(len(flags))}
        for i, block in enumerate(flags):
            a = factors[f"B{i}"]
            assert a.dtype.kind == "i" and a.ndim == 2 and a.shape[0] == block["n"]
            # Use Python integers for the Gram matrix and all subsequent sums.
            a = a.astype(object)
            blocks.append((a @ a.T)[np.tril_indices(block["n"])])
    gram = np.concatenate(blocks)
    at = bt = 0
    scores = []
    for name, n, b, s in rows:
        n, b, s = int(n), int(b), int(s)
        k = int(one[at])
        assert k == int(two[bt]) and n == 2*int(one[at+1])
        left = one[at+2:at+2+2*k].reshape(-1, 2)
        right = two[bt+1:bt+1+2*k].reshape(-1, 2)
        assert np.array_equal(left[left[:, 0].argsort()], right), name
        assert (right >= 0).all() and right[:, 0].max() < len(gram)
        numerator = int(right[:, 1].astype(object) @ gram[right[:, 0]])
        p = Q(n, 56)
        kernel = Q(b, 112) + Q(s, 504)
        scores.append(kernel - rho*p + m*(p-L) + Q(numerator, 40320 * 2**92))
        at += 2 + 2*k
        bt += 1 + 2*k
    assert at == len(one) and bt == len(two)
    top = max(scores)
    bound = rho + top/L
    assert m + bound - rho >= 0 and 0 < bound < EPS
    record = read(folder / "verified.json")
    digest = hashlib.sha256("".join(str(v)+"\n" for v in scores).encode()).hexdigest()
    assert digest == record["score_sha256"] and record["hosts"] == len(scores)
    assert record["max_host"] == hosts[scores.index(top)]
    assert Q(record["maximum"]) == top and Q(record["seed"]) == bound
    print("PASS both enumerations, all 170 Gram blocks and 12,346 scores, E[Psi] < 1/20000", flush=True)


def check_local(tmp):
    def check(summary, *cmd):
        result = json.loads(run(*cmd, capture=True))
        assert result == read(CERT / summary), summary
        return result

    prefix = tmp / "F74"
    run(compile_checker(tmp, LOCAL / "rook_profiles.cpp"), 74, prefix)
    run(compile_checker(tmp, LOCAL / "rook_double.cpp"), 74, tmp / "F74-double.tsv")
    for kind in ("root", "pair", "sensitivity", "double"):
        name = f"F74-{kind}.tsv"
        assert (tmp / name).read_bytes() == (LOCAL / name).read_bytes(), name
    run(compile_checker(tmp, LOCAL / "independent.cpp"), 74, prefix)
    masses = check("masses74.json", compile_checker(tmp, LOCAL / "rook_masses.cpp"), SRC / "sets74.tsv")
    assert masses["initial_negatives"] == masses["missing_mixed_ray"] == 0
    assert masses["smallest_interior_ray"] > 0
    assert (masses["chambers"], masses["monomials_each"]) == (5040, 3003)
    print("PASS the proportion inequality and its equality cases in 5,040 orders modulo symmetry", flush=True)

    grid = compile_checker(tmp, LOCAL / "root_grid.cpp")
    powers, pre = tmp / "powers", tmp / "poly-"
    run(sys.executable, LOCAL / "root_polynomials.py", 74, 50, powers)
    run(grid, powers, pre, capture=True)
    check_grid.check(74, 50, powers, pre)
    shutil.copyfile(LOCAL / "root_derivatives.py", tmp / "root_derivatives.py")
    run(sys.executable, tmp / "root_derivatives.py", 74)
    for k in range(3):
        name = f"F74-grad{k}.tsv"
        assert (tmp / name).read_bytes() == (LOCAL / name).read_bytes()
        run(grid, tmp / name, tmp / f"g{k}-", capture=True)
    s, radius = upper_sqrt(EPS), Q(7072, 10**6)
    assert s*s >= EPS and radius >= s and 2*DELTA+4*radius < 4*(Q(1, 9)-radius)
    assert 43161 >= 10**6*((1+9*s)**5-1-45*s)
    # The saved tree is checked entirely in integers. The separate search can
    # choose different separating weights, but tests every sign exactly.
    proof = check("independent-cover74.json", compile_checker(tmp, LOCAL / "rook_tree_check.cpp"),
                  pre, tmp / "g", CERT / "root74-tree.txt")
    assert proof["full_coordinate_orders"] == factorial(9) and proof["strict_leaves"] == 11376
    cover = json.loads(run(compile_checker(tmp, LOCAL / "rook_cover.cpp"),
                           pre, 50, 7072, 65000, 0, 5040, 18000, tmp / "g", 50, 43161, capture=True))
    assert cover["range"] == [0, 5040] and cover["unresolved"] == 0
    saved = read(CERT / "cover74.json")
    assert saved["nodes"] == proof["nodes"] and saved["unresolved"] == 0
    print("PASS 362,880 coordinate orders and 11,376 strict leaves, error degree < 13/200", flush=True)
    repair = check("repair74.json", sys.executable, LOCAL / "repair_ball.py", 74, 50, 50, 65000)
    assert Q(repair["eps"]) == Q(repair["eta"]) == EPS and Q(repair["degree"]) == DELTA
    assert Q(repair["gain_per_e"]) > Q(195, 1000)
    print("PASS rational gain per unit of error > 0.195", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--part", choices=("all", "seed", "local"), default="all")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    os.environ.update(OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    target = definitions()
    with tempfile.TemporaryDirectory(prefix="f74-") as folder:
        if args.part != "local":
            check_seed(Path(folder), target)
        if args.part != "seed":
            check_local(Path(folder))
    print("PASS F74", args.part)
