"""Sparse flag products and the ten-part Petersen observables used in SDP discovery."""
from pathlib import Path
from fractions import Fraction as Q
import os,tempfile,pickle,subprocess,json,gzip
import numpy as np
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT/'source/historical'
ELL=Q(480,11111)
def load_tables():
    cache=os.environ.get('PETERSEN_TABLE_CACHE')
    if cache:
        with open(cache,'rb') as f:return pickle.load(f)
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp);blocks=json.loads(gzip.decompress((ROOT/'source/flags.json.gz').read_bytes()))
        with (d/'flags').open('w') as fp:
            print(len(blocks),file=fp)
            for b in blocks:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=fp)
        targets=json.loads((ROOT/'source/targets.json').read_text())
        with (d/'flags.targets').open('w') as fp:
            for es in targets.values():print(sum(1<<(int(j)*(int(j)-1)//2+int(i)) for i,j in es),file=fp)
        subprocess.run(['g++','-O3','-std=c++17','-fopenmp',ROOT/'seed/products_permutation.cpp','-o',d/'counts'],check=True)
        subprocess.run([d/'counts',d/'flags',ROOT/'source/hosts.g6',d/'products'],check=True)
        data=np.memmap(d/'products',mode='r',dtype=np.uint32)
        coord=[];freq=[];rows=[];at=0
        seeds = [[int(row.split()[1]) for row in (ROOT/f'seed/F{f}-kernel.txt').read_text().splitlines()] for f in (26,47)]
        for h in range(12346):
            assert all(2*int(data[at+1+c]) == counts[h] for c,counts in enumerate(seeds))
            assert not np.any(data[at+3:at+8])
            n=int(data[at]);at+=8;rec=data[at:at+2*n].reshape(-1,2);at+=2*n
            coord.append(rec[:,0]);freq.append(rec[:,1]);rows.append(np.full(n,h,dtype='i4'))
        assert at==len(data)
        sizes=[b['n']*(b['n']+1)//2 for b in blocks]
        all_=sparse.csc_matrix((np.concatenate(freq).astype('i4'),(np.concatenate(rows),np.concatenate(coord))),shape=(12346,sum(sizes)))
        out=[];base=0
        for b,size in zip(blocks,sizes):
            i,j=np.triu_indices(b['n']);out.append(all_[:,base+j*(j+1)//2+i].tocsr());base+=size
        return out
def kernels(case,gamma):
    rows=[s.split() for s in (ROOT/f'seed/F{case}-kernel.txt').read_text().splitlines()]
    assert [r[0] for r in rows]==(ROOT/'source/hosts.g6').read_text().splitlines()
    values=np.array([[int(w) for w in r[1:]] for r in rows])
    return values[:,0]/56,values[:,1]/112+gamma*values[:,2]/560
