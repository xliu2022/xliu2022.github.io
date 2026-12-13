"""Verify the eight-vertex proof and the conditions for perfect stability of EI-07-08."""
import argparse
import gzip
import json
import os
import subprocess
import sys
import tempfile
from itertools import permutations, product
from math import comb, prod
from pathlib import Path

import networkx as nx
import numpy as np
from sage.all import AA, QQ, NumberField, PolynomialRing


ROOT = Path(__file__).resolve().parent
DENSITY = ROOT/'density'


def recheck_density(threads):
    with tempfile.TemporaryDirectory(prefix='ei78-stability-') as work:
        output = Path(work)/'density.json'
        standard_file = Path(work)/'standard.json'
        cmd = [sys.executable, DENSITY/'verify.py', '--threads', str(threads), '--output', output,
               '--standard-output', standard_file]
        run = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
        if run.returncode:
            sys.stderr.write(run.stdout)
            raise SystemExit(run.returncode)
        checked = json.loads(output.read_bytes())
        standard = json.loads(standard_file.read_bytes())
    assert checked == json.loads((DENSITY/'verification.json').read_bytes())
    assert checked['all_field_coefficients_agree_by_ten_point_interpolation']
    assert checked['zero_rows'] == 40 and checked['positive_rows'] == 12306
    assert standard['semidefinite_blocks'] == 169 and standard['types'] == [2, 4, 6]
    assert standard['zero_rows'] == 40 and standard['positive_rows'] == 12306
    assert standard['all_field_coefficients_agree_by_ten_point_interpolation']
    return checked, standard


def adjacent(i, j):
    return i == j == 3 or (i < 3 and j < 3 and i != j)


def mask(colors):
    return sum(1 << (j*(j-1)//2+i) for j in range(len(colors)) for i in range(j)
               if adjacent(colors[i], colors[j]))


def profiles(colors):
    return [sum(1 << i for i, root in enumerate(colors) if adjacent(c, root))
            for c in range(4)]


def flag_vector(meta, root_colors, weights):
    t = len(root_colors)
    assert meta['t'] == t and meta['root'] == mask(root_colors)
    result = [weights[0].parent()(0)] * meta['n']
    for colors in product(range(4), repeat=(8-t)//2):
        flag = meta['flag'][mask(root_colors+colors) >> comb(t, 2)]
        result[flag] += prod(weights[c] for c in colors)
    assert sum(result) == 1
    return result


def check_kernel(b, flag_probs, info, basis, factors, field):
    # In the data format the rows free+absent form an identity minor of E.
    # Its remaining row is given by solve. Thus E has n-1 independent columns.
    f, absent = basis['free'], basis['absent']
    pivot, = basis['pivot']
    n = basis['n']
    assert len(flag_probs) == n and sorted(f+absent+[pivot]) == list(range(n))
    assert factors[f'L{b}'].shape == (n-1, n-1)
    assert all(block != b for block, _, _ in info['coordinates'])
    row, = basis['solve']
    assert len(row) == len(f)
    for index, coeff in zip(f, row):
        entry = field([QQ(c) for c in coeff])
        assert flag_probs[index] + flag_probs[pivot]*entry == 0
    assert all(flag_probs[j] == 0 for j in absent)
    # The middle factor is 2^(-98) M M^T + 2^e I, hence positive definite.
    assert info['bits'] == 49 and isinstance(info['reserve_exponents'][b], int)
    return n, n-1


def target_mass(vector, flags, sig):
    # A two-tail flag gives the two one-tail signatures, up to their order.
    signatures = {}
    for bits, flag in enumerate(flags):
        pair = sorted([bits & 15, (bits >> 4) & 15])
        assert signatures.setdefault(flag, pair) == pair
    return sum(p*signatures[f].count(sig)/2 for f, p in enumerate(vector))


def realizes_template(g):
    def is_clique(graph, vertices):
        return graph.subgraph(vertices).number_of_edges() == comb(len(vertices), 2)

    # A nonempty detached clique has to be a whole connected component.
    for clique in [set(), *nx.connected_components(g)]:
        if not is_clique(g, clique):
            continue
        complement = nx.complement(g.subgraph(set(g)-clique))
        parts = list(nx.connected_components(complement))
        if len(parts) <= 3 and all(is_clique(complement, c) for c in parts):
            return True
    return False


def check_stability(density, standard):
    info = json.loads((DENSITY/'certificate.json').read_bytes())
    bases = json.loads(gzip.decompress((DENSITY/'basis.json.gz').read_bytes()))
    blocks = json.loads(gzip.decompress((DENSITY/'flags.json.gz').read_bytes()))
    polys = PolynomialRing(QQ, 'x')
    defining = polys(info['poly'])
    lo, hi = map(QQ, info['interval'])
    theta, = [r for r, _ in defining.roots(AA) if lo < r < hi]
    field = NumberField(defining, 'b')
    a = field([QQ(c) for c in info['source_root_in_field']])
    d = 1-3*a
    weights = [a, a, a, d]

    # The canonical labels have center 0, leaves 1 and 3, isolated vertex 2.
    root_colors = (0, 1, 3, 1)
    tau = mask(root_colors)
    assert tau == 9
    assignments = {colors for colors in product(range(4), repeat=4) if mask(colors) == tau}
    template_symmetries = [p+(3,) for p in permutations(range(3))]
    assert assignments == {tuple(sym[c] for c in root_colors) for sym in template_symmetries}
    sig = profiles(root_colors)
    assert sig == [10, 1, 11, 4] and len(set(sig)) == 4

    empty, = [j for j, b in enumerate(blocks) if b['t'] == 0]
    rooted, = [j for j, b in enumerate(blocks) if b['t'] == 4 and b['root'] == tau]
    z = flag_vector(blocks[empty], (), weights)
    w = flag_vector(blocks[rooted], root_colors, weights)
    assert all(flag_vector(blocks[rooted], c, weights) == w for c in assignments)
    assert [target_mass(w, blocks[rooted]['flag'], s) for s in sig] == weights
    with np.load(DENSITY/'factors.npz', allow_pickle=False) as factors:
        empty_size, empty_rank = check_kernel(empty, z, info, bases[empty], factors, field)
        rooted_size, rooted_rank = check_kernel(rooted, w, info, bases[rooted], factors, field)
    assert (empty_size, empty_rank, rooted_size, rooted_rank) == (11, 10, 272, 271)

    tau_index = blocks[empty]['flag'][tau]
    h = z[tau_index]
    assert h == 72*a**3*d
    assert info['reserve_exponents'][empty] == -24
    loss = QQ(1)/2**24 * h**2 / (1-2*h+empty_size*h**2)
    exact_loss = polys(loss.list())(theta)
    assert exact_loss > QQ(2)/10**9

    names = (DENSITY/'hosts.g6').read_text().splitlines()
    good = [i for i, s in enumerate(names) if realizes_template(nx.from_graph6_bytes(s.encode()))]
    assert good == info['eq'] and len(good) == 40 and len(names) == 12346

    return {
        'problem': 'EI-07-08',
        'root_graph': 'three-vertex path plus one isolated vertex',
        'root_mask': tau, 'homomorphisms': len(assignments), 'orbits_under_template_symmetry': 1,
        'neighbour_masks_at_root_for_A_B_C_D': sig, 'distinct_neighbour_masks': len(set(sig)),
        'unrooted_matrix': {'index': empty, 'dimension': empty_size, 'rank': empty_rank},
        'rooted_matrix': {'index': rooted, 'dimension': rooted_size, 'rank': rooted_rank},
        'tau_induced_probability_at_optimum': '72*a^3*(1-3*a)',
        'tau_free_asymptotic_loss_strictly_greater_than': '2/1000000000',
        'template_hosts_out_of_12346': len(good), 'template_hosts_are_exactly_zero_rows': True,
        'rooted_flag_marginals': ['a','a','a','1-3*a'],
        'density_slacks_sha256': density['slack_coefficients_sha256'],
        'positive_root_certificate': standard,
        'criterion': 'Bodnar-Pikhurko, Theorem 2.2, corank-one alternative',
        'conclusion': 'perfect stability toward blowups with variable integer part sizes; unique optimal limiting proportions',
    }


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run without -O because the verifier uses assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=min(os.cpu_count() or 1, 40))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    density, standard = recheck_density(args.threads)
    print('Both eight-vertex certificates verified.', flush=True)
    result = json.dumps(check_stability(density, standard), indent=2)+'\n'
    if args.output:
        args.output.write_text(result)
    print(result, end='')
