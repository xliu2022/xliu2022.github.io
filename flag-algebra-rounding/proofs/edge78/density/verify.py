"""Rebuild the two counts, check the construction, and verify the exact upper bound."""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from itertools import permutations, product
from pathlib import Path

import networkx as nx
import numpy as np
from sage.all import AA, PolynomialRing, QQ
from scipy import sparse

from certificate import (COUNT, ORDERS, ROOT, build_rows, corrected_slacks,
                         read_data, verify_signs)
from interpolate import check_interpolation


def check_flag_indices(blocks):
    def edges(n):
        return [(i, j) for j in range(n) for i in range(j)]

    def actions(pairs, orders):
        index = {edge: k for k, edge in enumerate(pairs)}
        return [[index[tuple(sorted((order[i], order[j])))] for i, j in pairs]
                for order in orders]

    def orbit(mask, moves):
        return {sum(1 << out for at, out in enumerate(move) if mask >> at & 1)
                for move in moves}

    assert [sum(b['t'] == t for b in blocks) for t in (0, 2, 4, 6)] == [1, 2, 11, 156]
    for t in (0, 2, 4, 6):
        pairs = edges(t)
        root_moves = actions(pairs, permutations(range(t)))
        remaining = set(range(1 << len(pairs)))
        q = (8 - t) // 2
        tail_pairs = edges(t + q)[len(pairs):]
        tail_moves = actions(tail_pairs, (tuple(range(t)) + tail
                             for tail in permutations(range(t, t + q))))
        for block in (b for b in blocks if b['t'] == t):
            roots = orbit(block['root'], root_moves)
            assert roots <= remaining
            remaining -= roots
            flags = block['flag']
            assert len(flags) == 1 << len(tail_pairs)
            seen, ids = set(), set()
            for raw, index in enumerate(flags):
                if raw in seen:
                    continue
                flags_of_raw = orbit(raw, tail_moves)
                assert all(flags[g] == index for g in flags_of_raw) and index not in ids
                seen.update(flags_of_raw)
                ids.add(index)
            assert ids == set(range(block['n']))
        assert not remaining


def adjacent(i, j):
    return (i == j == 3) or (i != j and i < 3 and j < 3)


def check_construction(info, field, theta, names):
    polynomials = PolynomialRing(QQ, 'x')
    root = field(list(map(QQ, info['source_root_in_field'])))
    alpha = polynomials(root.list())(theta)
    target = field(list(map(QQ, info['target'])))
    target_real = polynomials(target.list())(theta)
    p = polynomials([3, -40, 190, -390, 294])
    assert p(root) == 0
    assert [r for r, m in p.roots(AA) if QQ(176)/1000 < r < QQ(177)/1000] == [alpha]
    assignments = [0] * 8
    for colors in product(range(4), repeat=7):
        if sum(adjacent(colors[i], colors[j]) for j in range(7) for i in range(j)) == 8:
            assignments[7 - colors.count(3)] += 1
    assert assignments == [0, 0, 0, 630, 1260, 1260, 630, 0]
    assert sum(v * root**k * (1-3*root)**(7-k)
               for k, v in enumerate(assignments)) == target
    assert 630*root**3*(1-2*root)*(1-3*root)*(7*root**2-5*root+1) == target

    def signature(g):
        return tuple(sorted(d for _, d in g.degree()))

    candidates = {}
    for index in info['eq']:
        graph = nx.from_graph6_bytes(names[index].encode())
        candidates.setdefault(signature(graph), []).append((index, graph))
    support = set()
    for a in range(9):
        for b in range(9-a):
            for c in range(9-a-b):
                colors = [0]*a + [1]*b + [2]*c + [3]*(8-a-b-c)
                graph = nx.Graph()
                graph.add_nodes_from(range(8))
                graph.add_edges_from((i, j) for j in range(8) for i in range(j)
                                     if adjacent(colors[i], colors[j]))
                match, = [idx for idx, other in candidates.get(signature(graph), [])
                          if nx.is_isomorphic(graph, other)]
                support.add(match)
    assert sorted(support) == info['eq']
    return target_real, alpha, assignments


def enumerate_counts(work, blocks, threads):
    description, counts_file = work/'flags.txt', work/'counts.bin'
    with description.open('w') as out:
        print(len(blocks), file=out)
        for b in blocks:
            print(b['t'], b['root'], b['n'], len(b['flag']), file=out)
            print(*b['flag'], file=out)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    commands = []
    for name in ('enumerate', 'recount'):
        executable = work/name
        subprocess.run(['g++', '-std=c++17', '-O3', '-march=native', '-fopenmp',
                        str(ROOT/(name+'.cpp')), '-o', str(executable)], check=True)
        commands.append([executable, description, ROOT/'hosts.g6', counts_file])
    subprocess.run(commands[0], check=True, env=env)
    recount = subprocess.check_output(commands[1], env=env, text=True)
    print('Independent counts agree for', recount.strip(), 'nonzero entries.', flush=True)

    raw = np.memmap(counts_file, dtype=np.uint32, mode='r')
    start = 0
    cols, freq, hosts, targets = [], [], [], []
    for h in range(COUNT):
        size = int(raw[start])
        targets.append(int(raw[start+1]))
        entries = raw[start+2:start+2+2*size].reshape(size, 2)
        cols.append(entries[:, 0])
        freq.append(entries[:, 1])
        hosts.append(np.full(size, h, dtype='i4'))
        start += 2+2*size
    assert start == len(raw) and all(0 <= k <= 8 for k in targets)
    sizes = [b['n']*(b['n']+1)//2 for b in blocks]
    total = sparse.csc_matrix((np.concatenate(freq).astype('i4'),
                              (np.concatenate(hosts), np.concatenate(cols))),
                              shape=(COUNT, sum(sizes)))
    assert total.nnz == int(recount)
    matrices, offset = [], 0
    for block, size in zip(blocks, sizes):
        i, j = np.triu_indices(block['n'])
        matrices.append(total[:, offset+j*(j+1)//2+i].tocsr())
        offset += size
    return matrices, np.asarray(targets, dtype='i4'), total.nnz


def decimal_floor(x, digits):
    n = int((x * 10**digits).floor())
    return f'{n // 10**digits}.{n % 10**digits:0{digits}d}'


def check(output, threads, standard_output=None):
    info, bases, field, theta = read_data()
    names = (ROOT/'hosts.g6').read_text().splitlines()
    blocks = json.loads(gzip.decompress((ROOT/'flags.json.gz').read_bytes()))
    assert len(names) == COUNT and [b['n'] for b in blocks] == [b['n'] for b in bases]
    target, alpha, assignments = check_construction(info, field, theta, names)
    check_flag_indices(blocks)
    print('Construction and flag indices checked.', flush=True)
    with tempfile.TemporaryDirectory(prefix='ei78-verify-') as work:
        matrices, counts, nnz = enumerate_counts(Path(work), blocks, threads)
        residual, columns, common, scale = build_rows(info, bases, matrices, counts)
        check_num, check_den = check_interpolation(ROOT, Path(work)/'counts.bin', bases,
                                                  info, field, theta, COUNT)
        if standard_output is not None:
            from standard import check_standard
            check_standard(info, bases, field, theta, blocks, matrices, counts,
                           Path(work)/'counts.bin', standard_output)
    numerator, denominator = corrected_slacks(info, residual, columns, common, scale, field, theta)
    assert np.all(check_num*denominator == numerator*check_den)
    zero, margin, precision = verify_signs(numerator, denominator, info, theta)
    assert margin > QQ(2474)/10**10
    # Digest all four integer coefficients in each row and their common denominator.
    digest = hashlib.sha256((str(denominator)+'\n').encode('ascii'))
    for row in numerator:
        digest.update((' '.join(str(c) for c in row)+'\n').encode('ascii'))
    result = {
        'case': 'EI-07-08', 'order': 8, 'root_sizes': [0, 2, 4, 6],
        'semidefinite_blocks': len(bases), 'explicit_field_corrections': len(columns),
        'alpha_decimal_floor_30_places': decimal_floor(alpha, 30),
        'lambda_decimal_floor_30_places': decimal_floor(target, 30),
        'counts_of_seven_color_assignments_by_tripartite_vertices': assignments,
        'unlabelled_hosts': len(names), 'total_relabellings': COUNT*ORDERS,
        'distinct_labelled_graphs_covered': 2**28, 'independently_recounted_entries': int(nnz),
        'zero_rows': len(zero), 'positive_rows': COUNT-len(zero),
        'positive_slack_lower_bound': '2474/10000000000',
        'all_field_coefficients_agree_by_ten_point_interpolation': True,
        'sign_enclosure_precision_bits': precision, 'slack_coefficients_sha256': digest.hexdigest(),
    }
    report = json.dumps(result, indent=2, ensure_ascii=False)+'\n'
    if output:
        output.write_text(report)
    print(report, end='')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run without -O; assertions are part of the certificate checks.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=min(os.cpu_count() or 1, 32))
    parser.add_argument('--output', type=Path, help='Optional path for the JSON result')
    parser.add_argument('--standard-output', type=Path,
                        help='Also verify the positive-root certificate for stability')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    check(args.output, args.threads, args.standard_output)
