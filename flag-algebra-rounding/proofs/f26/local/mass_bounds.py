"""Exact Taylor-tensor and rational quadratic bounds in the tangent mass ball."""
from itertools import product,permutations,combinations
from collections import defaultdict,Counter
from fractions import Fraction as Q
from math import comb, factorial,lcm,isqrt
from pathlib import Path
import numpy as np
import json,argparse,hashlib
USED={}
ROOT=Path(__file__).resolve().parents[1]
def sqrt_up(n,den=10**12):
    n=Q(n);k=isqrt(n.numerator*den**2//n.denominator)
    return Q(k+(k*k*n.denominator<n.numerator*den**2),den)
def bern(d,k,j):
    return Q(comb(d-k[0],j-k[1]),comb(d,j)) if 0<=j-k[1]<=d-k[0] else Q(0)
def halves(M):
    trace=[M]
    while len(trace[-1])>1:trace.append([(x+y)/2 for x,y in zip(trace[-1],trace[-1][1:])])
    return [r[0] for r in trace],[r[-1] for r in reversed(trace)]
def lattice(M,depth):
    patches=[M]
    for _ in range(depth):
        patches=[list(zip(*Z)) for a in patches for y in zip(*(halves(row) for row in a)) for Z in zip(*(halves(col) for col in zip(*y)))]
    return [v for z in patches for row in z for v in row]
def pair_coefficients(depth):
    tables=defaultdict(dict)
    for line in (ROOT/'local/F26-pair.tsv').read_text().splitlines():
        i,j,*z=map(int,line.split());n=tuple(z[:10]);a,k,b,l,w=z[10:];assert max(a,b)<=4
        m=tables[j].setdefault(n,[[Q(0) for _ in range(5)] for _ in range(5)])
        for h,t in product(range(5),repeat=2):m[h][t]+=w*bern(4,(a,k),h)*bern(4,(b,l),t)
    return {t:(list(m),list(dict.fromkeys(zip(*(lattice(a,depth) for a in m.values()))))) for t,m in tables.items()}
def tensors(ns,d):
    norms=[None];raw=[None]
    for j in range(1,d+1):
        # The tensor is the number of ordered injections of j copies into source slots.
        B=np.zeros((len(ns),)+(10,)*j,dtype='i8')
        for row,n in enumerate(ns):
            digits=[h for h,m in enumerate(n) for _ in range(m)]
            for c in permutations(range(d),j):B[(row,)+tuple(digits[k] for k in c)]+=1
        T=B.copy()
        for axis in range(1,j+1):T=10*T-T.sum(axis=axis,keepdims=True)
        # The raw tensor is sparse; only entries with a positive raw multiplicity matter.
        gram=np.zeros((len(ns),len(ns)),dtype='i8')
        for k,b in enumerate(B.reshape(len(ns),-1)):
            use=np.flatnonzero(b)
            gram[k,:]=T.reshape(len(ns),-1)[:,use]@b[use]
        assert np.all(gram==gram.T)
        norms.append(gram)
        raw.append(T if j<=2 else None)
    return norms,raw
