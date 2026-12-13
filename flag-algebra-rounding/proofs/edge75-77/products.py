"""Generate and independently recount the eight targets and all flag products."""
import gzip
import json
import os
import subprocess
from itertools import permutations
from pathlib import Path
import numpy as np
from scipy import sparse

ROOT = Path(__file__).resolve().parent
COUNT = 12346
CASES = (62, 63, 66, 72, 73, 74, 75, 77)
BLOCKS = json.loads(gzip.decompress((ROOT/'flags.json.gz').read_bytes()))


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
        targets.append(raw[start+1:start+9])
        entries = raw[start+9:start+9+2*size].reshape(size, 2)
        cols.append(entries[:, 0])
        freq.append(entries[:, 1])
        hosts.append(np.full(size, h, dtype='i4'))
        start += 9+2*size
    assert start == len(raw)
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
    return matrices, dict(zip(CASES, np.asarray(targets, dtype='i4').T)), total.nnz


