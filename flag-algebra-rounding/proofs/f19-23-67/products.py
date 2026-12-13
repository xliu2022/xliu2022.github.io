"""Independent orbit catalogue and exact flag-pair multiplicities."""
from pathlib import Path
from itertools import permutations
import gzip
import json
import os
import subprocess
import numpy as np
from scipy import sparse
from verify_upper import CASES, ROOT, enumerate_products

BLOCKS = json.loads(gzip.decompress((ROOT / 'all_flags.json.gz').read_bytes()))

def check_complete_flags():
    """Verify exactly one ordered root representative per isomorphism class
    and exactly one flag index per orbit under permutations of its tail.
    """
    def edges(n):
        return [(i,j) for j in range(n) for i in range(j)]
    def actions(pairs, orders):
        index={e:k for k,e in enumerate(pairs)}
        return [[index[tuple(sorted((order[i],order[j])))] for i,j in pairs] for order in orders]
    def orbit(mask, moves):
        return {sum(1<<out for at,out in enumerate(image) if mask>>at&1) for image in moves}
    for t in (0,2,4,6):
        root_pairs=edges(t)
        root_moves=actions(root_pairs,permutations(range(t)))
        remaining=set(range(1<<len(root_pairs)))
        q=(8-t)//2
        tail_pairs=edges(t+q)[len(root_pairs):]
        tail_orders=(tuple(range(t))+tail for tail in permutations(range(t,t+q)))
        moves=actions(tail_pairs,tail_orders)
        for b in (b for b in BLOCKS if b['t']==t):
            root_orbit=orbit(b['root'],root_moves)
            assert root_orbit<=remaining
            remaining-=root_orbit
            flags=b['flag'];assert len(flags)==1<<len(tail_pairs)
            seen=set();identifiers=set()
            for raw,index in enumerate(flags):
                if raw in seen:continue
                group=orbit(raw,moves)
                assert all(flags[g]==index for g in group) and index not in identifiers
                seen.update(group);identifiers.add(index)
            assert identifiers==set(range(b['n']))
        assert not remaining

def generate(directory, threads):
    check_complete_flags()
    counts_path = enumerate_products(directory, threads, BLOCKS)
    table = np.memmap(counts_path, dtype=np.uint32, mode='r')
    ix = 0
    coord, freq, hosts, target = [], [], [], []
    for h in range(12346):
        length = int(table[ix])
        target.append(table[ix+1:ix+1+len(CASES)])
        row = table[ix+1+len(CASES):ix+1+len(CASES)+2*length].reshape(-1,2)
        coord.append(row[:,0])
        freq.append(row[:,1])
        hosts.append(np.full(length,h,dtype='i4'))
        ix += 1+len(CASES)+2*length
    assert len(table) == ix
    sizes = [b['n']*(b['n']+1)//2 for b in BLOCKS]
    total = sparse.csc_matrix((np.concatenate(freq).astype('i4'),
                               (np.concatenate(hosts), np.concatenate(coord))),
                              shape=(12346,sum(sizes)))
    matrices = []
    offset = 0
    for b,s in zip(BLOCKS,sizes):
        n = b['n']
        i,j = np.triu_indices(n)
        cols = offset+j*(j+1)//2+i
        matrices.append(total[:,cols].tocsr())
        offset += s
    exe = directory / 'catalog'
    subprocess.run(['g++','-O3','-fopenmp',str(ROOT/'catalog.cpp'),'-o',exe],check=True)
    for n in range(1,9):
        graphs = ROOT / ('hosts.g6' if n==8 else f'h{n}.g6')
        (directory/f'h{n}.g6').symlink_to(graphs)
        subprocess.run([exe,str(n),graphs,directory/f'map{n}.bin',directory/f'orbit{n}.txt'],
                       env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    return matrices, np.array(target).T
