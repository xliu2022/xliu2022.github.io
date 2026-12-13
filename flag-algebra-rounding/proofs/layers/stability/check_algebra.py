#!/usr/bin/env python3
"""Exact coefficient and projection checks that do not use a numerical solver."""
from collections import Counter
from itertools import combinations, permutations, product
import json
from math import prod
import subprocess

from enumerate import nauty


def matrix(n, arcs):
    # 1 means forward, -1 backward, 0 absent (also on the diagonal).
    graph = [[0] * n for _ in range(n)]
    for u, v in arcs:
        graph[u][v], graph[v][u] = 1, -1
    return graph


def sample_pattern(graph, vertices):
    return tuple(graph[vertices[i]][vertices[j]] for i, j in combinations(range(len(vertices)), 2))


def verify_transfer():
    h = matrix(4, [(0, 1), (0, 2), (1, 3), (2, 3), (0, 3)])
    patterns = {sample_pattern(h, p) for p in permutations(range(4))}
    pairs = list(combinations(range(4), 2))
    checks = 0
    for code in product((0, 1, -1), repeat=6):
        arcs = [(i, j) if sign == 1 else (j, i) for (i, j), sign in zip(pairs, code) if sign]
        graph = matrix(4, arcs)
        # Enumerate four independent labelled draws, including repeated types.
        poly = Counter(tuple(sorted(t)) for t in product(range(4), repeat=4)
                       if sample_pattern(graph, t) in patterns)
        for u, v in pairs:
            if graph[u][v]:
                continue
            derivative = Counter()
            for term, coefficient in poly.items():
                for i, j in permutations(range(4), 2):
                    if term[i] in (u, v) and term[j] in (u, v):
                        other = tuple(term[k] for k in range(4) if k != i and k != j)
                        derivative[other] += coefficient * (1 if term[i] == term[j] else -1)
            rhs = Counter()
            for s, t in arcs:
                through_u = graph[s][u] == graph[u][t] == 1
                through_v = graph[s][v] == graph[v][t] == 1
                rhs[tuple(sorted((s, t)))] += 24 * (through_u != through_v)
            assert all(derivative[key] == rhs[key] for key in derivative.keys() | rhs.keys())
            checks += 1
    return checks


def pivot(graph, p):
    new = [row.copy() for row in graph]
    for i in range(len(graph)):
        for j in range(len(graph)):
            if graph[i][p] == graph[p][j] == 1:
                new[i][j], new[j][i] = 1, -1
    return new


def middle(graph, vertices):
    for i, j, k in permutations(vertices):
        if graph[i][j] == graph[j][k] == graph[i][k] == 1:
            return j
    return None


def verify_pivot():
    for code in product((1, -1), repeat=6):
        graph = matrix(4, [(i, j) if sign == 1 else (j, i)
                           for (i, j), sign in zip(combinations(range(4), 2), code)])
        change = [0] * 4
        cycles = []
        for p in range(4):
            rest = tuple(i for i in range(4) if i != p)
            before, after = middle(graph, rest), middle(pivot(graph, p), rest)
            if before is None:
                cycles.append(rest)
            else:
                change[before] -= 1
            if after is not None:
                change[after] += 1
        assert change == [int(len(cycles) == 2 and sum(i in c for c in cycles) == 1) for i in range(4)]


def project(graph):
    n = len(graph)
    weights = list(range(1, n + 1))
    active, numerator = set(), 0
    for s, t in permutations(range(n), 2):
        if graph[s][t] != 1:
            continue
        between = {v for v in range(n) if graph[s][v] == graph[v][t] == 1}
        if any(graph[u][v] == 0 for u in between for v in set(range(n)) - between):
            return None
        active.update(between)
        numerator += weights[s] * weights[t] * sum(weights[u] * weights[v]
            for u, v in product(between, repeat=2) if graph[u][v] == 0)

    # Each active missing-pair component is independent, so it is one closed
    # missing neighbourhood. Keep every other vertex as its own part.
    parts = []
    used = set()
    for u in range(n):
        if u not in used:
            part = [v for v in range(n) if graph[u][v] == 0] if u in active else [u]
            assert not used.intersection(part)
            parts.append(part)
            used.update(part)
    masses = [sum(weights[i] for i in part) for part in parts]
    projection_sum = 0
    trials = 0
    for reps in product(*parts):
        arcs = []
        for i, j in combinations(range(len(parts)), 2):
            sign = graph[reps[i]][reps[j]]
            arcs.append((j, i) if sign == -1 else (i, j))
        tournament = matrix(len(parts), arcs)
        score = 0
        for i, j, k in permutations(range(len(parts)), 3):
            if tournament[i][j] == tournament[j][k] == tournament[i][k] == 1:
                score += masses[i] * masses[j] ** 2 * masses[k]
        projection_sum += score * prod(weights[r] for r in reps)
        trials += 1
    assert projection_sum >= numerator * prod(masses)
    return trials


def verify_projections():
    results = {}
    for n in (4, 5, 6):
        raw = subprocess.check_output([nauty("geng"), "-q", str(n)])
        lines = subprocess.check_output([nauty("directg"), "-qoT"], input=raw).splitlines()
        valid = trials = 0
        for line in lines:
            n_read, m, *endpoints = map(int, line.split())
            assert n_read == n and len(endpoints) == 2 * m
            result = project(matrix(n, zip(endpoints[::2], endpoints[1::2])))
            if result is not None:
                valid += 1
                trials += result
        results[n] = {"p_graphs": valid, "representative_choices": trials}
    return results


if __name__ == "__main__":
    verify_pivot()
    print(json.dumps({"symbolic_transfer_checks": verify_transfer(), "pivot_tournaments": 64,
                      "weighted_projections": verify_projections()}, indent=2))
