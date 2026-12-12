"""Conditional flag SDP for cancellative triples. Run with ./sage --nodotsage -python."""

import argparse
import json
import multiprocessing as mp
import os
import pickle
import subprocess
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sage.all import QQ, ZZ, matrix
from sage.algebras.combinatorial_theory import Theory, combine
from sage.features.nauty import NautyExecutable

HERE = Path(__file__).resolve().parent
X = QQ(21) / 25
Y = QQ(3) / 25
FANO = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5),
        (1, 4, 6), (2, 3, 6), (2, 4, 5)]


def make_theory(cache):
    graph = Theory("OtherTwoGraph", arity=2, relation_name="edges2")
    triples = Theory("OtherThreeGraph", arity=3, relation_name="edges3")
    theory = combine("TwoThreeGraph", graph, triples)
    for item in [graph, triples, theory]:
        item._calcs_dir = lambda: str(cache)
        item.no_question()
        item.printlevel(0)
    theory.exclude([theory.pattern(3, edges2_m=[(0, 1)], edges3=[(0, 1, 2)]),
                    theory.pattern(4, edges2=[(2, 3)], edges3=[(0, 1, 2), (0, 1, 3)])])
    s = theory(2, edges2=[(0, 1)])
    e = theory(3, edges2=list(combinations(range(3), 2)), edges3=[(0, 1, 2)])
    return theory, s, e


def seed_six(theory, cache):
    # The stock mixed generator first enumerates *unrestricted* 3-graphs.
    # For six vertices generate this same unlabelled basis directly instead.
    exe = cache / "hosts"
    subprocess.run(["g++", "-O3", "-std=c++20", str(HERE/"hosts.cpp"), "-o", str(exe)], check=True)
    graphs = subprocess.check_output([NautyExecutable("geng").absolute_filename(), "-q", "6"])
    data = subprocess.check_output([str(exe)], input=graphs)
    pairs = list(combinations(range(6), 2))
    triples = list(combinations(range(6), 3))
    flags = []
    for line in data.splitlines():
        _, g, h = map(int, line.split())
        flags.append(theory(6, edges2=[p for i,p in enumerate(pairs) if g >> i & 1],
                            edges3=[p for i,p in enumerate(triples) if h >> i & 1]))
    if len(flags) != 804 or len(set(flags)) != 804:
        raise ValueError("Incomplete six-point basis")
    for n in (6, ZZ(6)):
        key = ("generate", n, theory._serialize(theory.get_total_excluded(n)), theory.empty()._serialize())
        theory._save(tuple(flags), key)


def basis_check(theory, cert):
    n = cert["target size"]
    if cert["base flags"] != [f._pythonize() for f in theory.generate(n)]:
        raise ValueError("Base flags or their ordering changed")
    for (k, (size, roots, relations)), flags in cert["typed flags"].items():
        t = theory(size, ftype=roots, **dict(relations))
        if flags != [f._pythonize() for f in theory.generate(k, t)]:
            raise ValueError("Rooted flags or their ordering changed")


def conditions(s, e, strengthened):
    eq = s - X
    result = [eq, -eq]
    if strengthened:
        # The maximum is at least Y by the explicit Fano construction.
        result.append(e - Y)
    return result


def fano_model(theory, order):
    weights = [QQ(1) / 5] * 3 + [QQ(1) / 10] * 4
    return theory.blowup_construction(order, weights,
                                      edges2=list(combinations(range(7), 2)), edges3=FANO)


def rationalize(cert, denom):
    # Round the Gram factor before multiplying, as in the original exploratory runs.
    blocks = []
    for flags, entries in zip(cert["typed flags"].values(), cert["X matrices"]):
        size = len(flags)
        upper = np.triu_indices(size)
        symmetric = np.zeros((size, size))
        symmetric[upper] = entries
        symmetric[upper[1], upper[0]] = entries
        values, vectors = np.linalg.eigh(symmetric)
        factor = np.rint(vectors * np.sqrt(np.maximum(values, 0)) * denom)
        integer_factor = matrix(ZZ, factor.astype(object).tolist())
        gram = integer_factor * integer_factor.T
        blocks.append([Fraction(int(gram[i, j]), denom**2)
                       for i in range(size) for j in range(i, size)])
    return {"target size": cert["target size"], "base flags": cert["base flags"],
            "typed flags": cert["typed flags"], "X matrices": blocks,
            "e vector": [Fraction(max(0, round(v * denom)), denom) for v in cert["e vector"]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", type=int, nargs="*", default=[4, 5, 6])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--strengthen", action="store_true", help="also assume e >= 3/25 and use empty-type squares")
    mode.add_argument("--edge-only", action="store_true", help="add e >= 3/25 only")
    mode.add_argument("--empty-only", action="store_true", help="add empty-type squares only")
    parser.add_argument("--exact-fano", action="store_true", help="use the Fano kernel and Toolbox exact rounding")
    parser.add_argument("--denom", type=int, default=10**9)
    parser.add_argument("--verify", type=Path, help="verify a local certificate generated by this script")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    verify_path = args.verify.resolve() if args.verify else None
    workers = min(8, mp.cpu_count())
    mp.cpu_count = lambda: workers + 1
    with TemporaryDirectory(prefix="fano-flags-") as directory:
        cache = Path(directory)
        os.chdir(cache)
        theory, s, e = make_theory(cache)
        if verify_path or 6 in args.orders:
            seed_six(theory, cache)
        if verify_path:
            with verify_path.open("rb") as f:
                cert = pickle.load(f)
            basis_check(theory, cert)
            ans = theory.verify(cert, target_element=e, positives=conditions(s, e, cert["strengthened"]))
            assert ans == QQ(cert["upper"]) and ans >= Y
            return
        construction = fano_model(theory, 3)
        assert construction.density(s) == X and construction.density(e) == Y
        print("Verified Fano densities", X, Y, flush=True)
        for n in args.orders:
            edge_assumption = args.strengthen or args.edge_only
            positives = conditions(s, e, edge_assumption)
            types = theory._get_relevant_ftypes(n)
            if args.strengthen or args.empty_only:
                types.append((n // 2, theory.empty(), n))
            hosts = len(theory.generate(n))
            print("Starting order", n, "with", hosts, "base flags", flush=True)
            name = f"n{n}" + ("-strengthened" if args.strengthen else
                              "-edge" if args.edge_only else "-empty" if args.empty_only else "")
            if args.exact_fano:
                name += "-fano"
                model = fano_model(theory, n)
                assert model.density(s) == X and model.density(e) == Y
                cert = theory.optimize(e, n, positives=positives, specific_ftype=types,
                                       construction=model, file="notebook", exact=True, denom=args.denom,
                                       kernel_threshold=1e-7, kernel_denom=10**4,
                                       slack_threshold=1e-8, linear_threshold=1e-7, printlevel=0)
                numerical = None
                print(name, "Toolbox rational rounding", cert["result"], flush=True)
            else:
                numeric = theory.optimize(e, n, positives=positives, specific_ftype=types,
                                          construction=[], file="notebook", exact=False, printlevel=0)
                numerical = numeric["result"]
                print(name, "numerical", numerical, flush=True)
                cert = rationalize(numeric, 10**10)
            basis_check(theory, cert)
            upper = theory.verify(cert, target_element=e, positives=positives)
            assert upper.parent() is QQ and upper >= Y
            cert.update(strengthened=edge_assumption, upper=str(upper))
            if args.exact_fano and upper == Y and n == 6 and edge_assumption:
                from verify import export_certificate
                export_certificate(cert, out / (name + ".json.gz"))
            with (out / (name + ".pickle")).open("wb") as f:
                pickle.dump(cert, f)
            result = {"order": n, "hosts": hosts, "numeric": numerical,
                      "upper": str(upper), "decimal": float(upper),
                      "gap": float(upper-Y), "extra_edge_assumption": edge_assumption}
            (out / (name + ".json")).write_text(json.dumps(result, indent=2) + "\n")
            print(result, flush=True)


if __name__ == "__main__":
    main()
