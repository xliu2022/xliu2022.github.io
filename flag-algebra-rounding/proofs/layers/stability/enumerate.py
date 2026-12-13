#!/usr/bin/env python3
"""Check all oriented graph isomorphism types of orders 4 through 7. JSON on stdout."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, permutations
import json
from math import comb, factorial
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def nauty(name):
    directory = os.environ.get("NAUTY_BIN")
    if directory:
        return str(Path(directory) / name)
    local = Path(__file__).resolve().parents[1] / "local" / "bin" / name
    return str(local) if local.is_file() else (shutil.which(name) or "nauty-" + name)


def burnside(n):
    """Count isomorphism classes independently of geng and directg."""
    pairs = list(combinations(range(n), 2))
    total = 0
    for permutation in permutations(range(n)):
        seen = set()
        free_orbits = 0
        for a, b in pairs:
            if (a, b) in seen:
                continue
            u, v = a, b
            while True:
                seen.add((min(u, v), max(u, v)))
                u, v = permutation[u], permutation[v]
                if (u, v) == (a, b) or (u, v) == (b, a):
                    break
            free_orbits += (u, v) == (a, b)
        total += 3 ** free_orbits
    assert total % factorial(n) == 0
    return total // factorial(n)


def best_layered_count(n):
    best = [0] * (n + 1)
    for b in range(1, n + 1):
        best[b] = max(best[a] + a * comb(b - a, 2) * (n - b) for a in range(b))
    return best[n]


def optimal_layer_sizes(n, best):
    answers = []
    for k in range(n):
        for inside in combinations(range(1, n), k):
            cuts = (0, *inside, n)
            intervals = list(zip(cuts, cuts[1:]))
            if sum(a * comb(b - a, 2) * (n - b) for a, b in intervals) == best:
                answers.append([b - a for a, b in intervals])
    return answers


def run_shard(file, checker):
    with subprocess.Popen([nauty("directg"), "-qoT", file], stdout=subprocess.PIPE) as gen:
        result = subprocess.run([checker], stdin=gen.stdout, capture_output=True, check=True)
        gen.stdout.close()
        if gen.wait() != 0:
            raise RuntimeError(f"directg failed on {file.name}")
    values = list(map(int, result.stdout.split()))
    if len(values) != 9:
        raise ValueError("Incomplete verifier output")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(56, len(os.sched_getaffinity(0))))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    results = []
    with tempfile.TemporaryDirectory(prefix="or22-enum-") as temp, ThreadPoolExecutor(args.workers) as pool:
        directory = Path(temp)
        checker = directory / "check_graphs"
        cpp = Path(__file__).with_name("check_graphs.cpp")
        subprocess.run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", cpp, "-o", checker], check=True)
        for n in range(4, 8):
            input_graphs = subprocess.check_output([nauty("geng"), "-q", str(n)]).splitlines(keepends=True)
            count = min(len(input_graphs), args.workers * 4)
            shards = []
            for k in range(count):
                file = directory / f"{n}-{k}.g6"
                file.write_bytes(b"".join(input_graphs[k::count]))
                shards.append(file)
            records = list(pool.map(lambda path: run_shard(path, checker), shards))
            best = max(record[5] for record in records)
            winners = [record for record in records if record[5] == best]
            total, with_p, no_bad, anchors, large_anchors = map(sum, zip(*(r[:5] for r in records)))
            win, win_bad, win_not_p = map(sum, zip(*(r[6:] for r in winners)))
            orbit_count = burnside(n)
            assert total == orbit_count and best == best_layered_count(n)
            results.append(dict(n=n, oriented_classes=total, burnside_classes=orbit_count, property_p=with_p,
                                neither_bad_triple=no_bad, transitive_quartets_checked_on_p=anchors,
                                quartets_with_nontrivial_middle_component=large_anchors,
                                max_induced_copies=best, maximizing_classes=win,
                                maximizing_classes_with_bad_triple=win_bad, maximizing_classes_failing_p=win_not_p,
                                optimal_ordered_layer_sizes=optimal_layer_sizes(n, best)))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
