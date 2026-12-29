"""Unlabelled split counts for all eight-vertex hosts, no solver dependencies."""
from itertools import combinations, permutations
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
def bit(i,j):
    i,j = sorted((i,j))
    return 1 << (i+j*(j-1)//2)

def induced(U, seq):
    out = np.zeros_like(U)
    for j,t in enumerate(seq):
        for i,s in enumerate(seq[:j]):
            out += ((U & bit(s,t)) != 0) * bit(i,j)
    return out

def census():
    lines = (HERE.parent/'flag/hosts.g6').read_bytes().split()
    assert len(lines)==12346 and all(len(t)==6 and t[0]==71 and all(63<=a<=126 for a in t[1:]) for t in lines)
    U = np.array([sum(((t[1+i//6]-63)>>(5-i%6)&1)<<i for i in range(28)) for t in lines], dtype='i4')
    tags = {}
    out = {}
    for k,n in ((3,4),(4,11),(5,34)):
        V = np.arange(1<<(k*(k-1)//2), dtype='i4')
        least = V.copy()
        for perm in permutations(range(k)):
            least = np.minimum(least, induced(V,perm))
        reps,tags[k] = np.unique(least,return_inverse=True)
        assert len(reps)==n
        out['r'+str(k)] = reps
    rows = np.arange(len(U))
    for k,m,n,name in ((3,4,34,'C35'),(4,11,11,'C44')):
        C = np.zeros((len(U),m,n),dtype='i2')
        for S in combinations(range(8),k):
            T = [a for a in range(8) if a not in S]
            i = tags[k][induced(U,S)]
            j = tags[8-k][induced(U,T)]
            C[rows,i,j] += 1
        assert np.all(C.sum(axis=(1,2))==(56 if k==3 else 70))
        if k==4: assert np.array_equal(C,C.transpose(0,2,1))
        out[name] = C
    return out
