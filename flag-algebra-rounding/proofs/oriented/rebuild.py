"""Rebuild a four-block exact certificate from the Bozyk--Grzesik--Kielak graph27.cert file."""
import argparse
import gzip
import json
import os
from fractions import Fraction
from itertools import permutations
from math import ceil, log2
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import linalg, sparse
from sage.all import QQ, ZZ, matrix, vector

from circle_face import FOUR, PAIR_INDEX, digit, encode, pairs, recover, relabel
from verify import HERE, OFFSETS, SIZES, check, enumerate_products, require

PUBLISHED = Fraction(491913175465823271551,3320413933267719290880)
# For the four original root types only, these three additional rows attain equality.
FOUR_EXTRA = (299298,326136,326298)


def flagmatic_code(text):
    digits = text.split(':')[1].split('(')[0]
    arcs = {(int(i)-1,int(j)-1) for i,j in zip(digits[::2],digits[1::2])}
    return encode(int((i,j) in arcs) + 2*int((j,i) in arcs) for i,j in pairs(int(text[0])))


def original_factors(path, products):
    hosts, cols, counts, starts = products
    c = json.loads(path.read_text())
    factors = {}
    packed = np.zeros(OFFSETS[-1],dtype=object)
    for typ, flags, diag, raw in zip(c['types'],c['flags'],c['qdash_matrices'],c['r_matrices']):
        require(all(row == [1]+[0]*(len(row)-1) for row in diag), 'expected identity Q prime')
        t = int(typ[0])
        r = flagmatic_code(typ)
        p = min(permutations(range(t)),key=lambda p:relabel(r,p))
        canonical = relabel(r,p)
        b = 1+canonical if t == 2 else 3+FOUR.index(canonical)
        order = []
        for flag in flags:
            h = flagmatic_code(flag)
            if t == 2:
                code = encode([digit(h,i,s) for s in (2,3) for i in p] + [digit(h,2,3)])
                order.append(PAIR_INDEX[code])
            else:
                order.append(encode(digit(h,i,4) for i in p))
        require(sorted(order) == list(range(SIZES[b])), 'published flag numbering')
        scale = 2**32
        values = [[Fraction(x)*scale for x in row] for row in raw]
        require(all(v.denominator == 1 for row in values for v in row), 'published factor denominator')
        L = np.zeros((len(flags),len(flags)),dtype=object)
        L[order] = [[int(x) for x in row] for row in values]
        factors[b] = L.astype(float)/scale
        packed[OFFSETS[b]:OFFSETS[b+1]] = (L@L.T)[np.tril_indices(SIZES[b])]
    flag_sums = np.add.reduceat(packed[cols]*counts.astype(object),starts)
    nums = flag_sums + 48*hosts[:,1].astype(object)*scale**2
    bound = Fraction(int(max(nums)),720*scale**2)
    require(bound == PUBLISHED == Fraction(c['bound']), 'original upper bound')
    return factors


def compressed_products(T, rows, E, b):
    n = SIZES[b]
    sub = T[rows, OFFSETS[b]:OFFSETS[b+1]]
    h, coord, value = sparse.find(sub)
    i, j = np.tril_indices(n)
    array = np.zeros((len(rows),n,n))
    i, j = i[coord], j[coord]
    array[h,i,j] = array[h,j,i] = value*np.where(i==j,2,1)
    return (E.T@array@E)/1440


def entire_slacks(products, bases, Y):
    hosts, cols, counts, starts = products
    packed = np.zeros(OFFSETS[-1])
    for b,e in bases.items():
        packed[OFFSETS[b]:OFFSETS[b+1]] = (e@Y[b]@e.T)[np.tril_indices(SIZES[b])]
    return 4/27 - hosts[:,1]/15 - np.add.reduceat(packed[cols]*counts,starts)/720


def improve(products, T, rows, bases, factors):
    y, roots, columns, directions = {}, {}, [], []
    for b,e in bases.items():
        f = linalg.pinv(e)@factors[b]
        y[b] = f@f.T
        ev,V = linalg.eigh(y[b])
        require(min(ev)>0,'original projected matrix')
        roots[b] = V*np.sqrt(ev)
        N = compressed_products(T,rows,e@roots[b],b)
        i,j = np.triu_indices(e.shape[1])
        columns.append(N[:,i,j]*np.where(i==j,1.,np.sqrt(2.)))
        directions.append((b,i,j))
    C = np.hstack(columns)
    norms = np.linalg.norm(C,axis=1)
    norms[norms < 1e-12] = 1
    B = C/norms[:,None]
    eigen,U = linalg.eigh(B@B.T)
    keep = eigen>eigen[-1]*1e-14
    V = U[:,keep]
    rhs = entire_slacks(products,bases,y)[rows]/norms
    correction = B.T@(V@((V.T@rhs)/eigen[keep]))
    pos = 0
    for b,i,j in directions:
        Z = np.zeros_like(y[b])
        Z[i,j] = Z[j,i] = correction[pos:pos+len(i)]/np.where(i==j,1.,np.sqrt(2.))
        y[b] += roots[b]@Z@roots[b].T
        pos += len(i)
    return y


def rationalize(products, T, rows, bases, y):
    hosts, cols, counts, starts = products
    coordinates, parts, scales = [], [], []
    bits = 28
    unit = 2**bits
    blocks = {}
    packed = np.zeros(OFFSETS[-1],dtype=object)
    for b,e in bases.items():
        n = SIZES[b]
        eig = float(linalg.eigvalsh(y[b],subset_by_index=(0,0))[0])
        require(eig > 0,'interior reduced matrix')
        reserve = 1 << (2*bits-ceil(-log2(eig/3)))
        factor = linalg.cholesky((y[b]+y[b].T)/2-(reserve/unit**2)*np.eye(e.shape[1]),lower=True)
        L = np.rint(unit*factor).astype(np.int64)
        U = e.astype(object)@L.astype(object)
        G = U@U.T + reserve*(e.astype(object)@e.T)
        packed[OFFSETS[b]:OFFSETS[b+1]] = G[np.tril_indices(n)]
        blocks[b] = dict(index=b,E=e.tolist(),L=L.tolist(),reserve=str(reserve),corrections=[])
        N = compressed_products(T,rows,e,b)
        i,j = np.triu_indices(e.shape[1])
        C = np.rint(N[:,i,j]*np.where(i==j,720.,1440.)).astype(np.int64)
        keep = np.flatnonzero(np.any(C,axis=0))
        parts.append(C[:,keep])
        coordinates.extend((b,int(i[k]),int(j[k])) for k in keep)
        scales.extend([eig]*len(keep))
    C = np.hstack(parts)
    ev,U = linalg.eigh(C.astype(float)@C.T)
    rank = int(np.sum(ev>ev[-1]*1e-12))
    independent = linalg.qr(U[:,-rank:].T,pivoting=True,mode='economic')[2][:rank]
    pivot = linalg.qr(C[independent]*np.array(scales),mode='economic',pivoting=True)[2][:rank]
    raw = np.add.reduceat(packed[cols]*counts.astype(object),starts)[rows]
    rhs = (320-144*hosts[rows,1]).astype(object)*unit**2-3*raw
    M = matrix(ZZ,C[:,pivot])
    selected = M.matrix_from_rows([int(i) for i in independent])
    relations = M.transpose().change_ring(QQ).right_kernel_matrix(basis='pivot')
    require(selected.rank() == rank and (relations * matrix(ZZ,C)).is_zero(), 'exact equality rank')
    sol = selected.solve_right(vector(ZZ,[int(v) for v in rhs[independent]]))/3
    s = sol.denominator()
    z = [int(v*s) for v in sol]
    require(list(3*M*vector(ZZ,z)) == [int(v)*s for v in rhs], 'exact equality correction')
    for k,v in zip(pivot,z):
        b,i,j = coordinates[k]
        if v:
            blocks[b]['corrections'].append([i,j,str(v)])
    return {'format':1,'factor_bits':bits,'correction_denominator':str(s),'blocks':list(blocks.values())}, rank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path, help='graph27.cert inside certificates.7z from arXiv:2010.11664v2')
    parser.add_argument('output', type=Path, help='new .json.gz file')
    parser.add_argument('--workers', type=int, default=min(32,os.cpu_count() or 1))
    args = parser.parse_args()
    if args.workers < 1 or args.output.exists():
        parser.error('a positive worker count and a new output path are required')
    with TemporaryDirectory(prefix='or27-rebuild-') as folder:
        tmp = Path(folder)
        data = enumerate_products(tmp,args.workers)
        original = original_factors(args.original,data)
        bases, forced, witness = recover(data)
        bases = {k:bases[k] for k in sorted(original)}
        hosts, cols, counts, starts = data
        T = sparse.csr_matrix((counts.astype(float),cols,np.r_[starts,len(cols)]),shape=(len(hosts),OFFSETS[-1]))
        y = improve(data,T,forced,bases,original)
        extras = np.searchsorted(hosts[:,0],FOUR_EXTRA)
        require(list(hosts[extras,0]) == list(FOUR_EXTRA),'four-type extra hosts')
        candidate,rank = rationalize(data,T,np.union1d(forced,extras),bases,y)
        path = tmp/'new.json.gz'
        path.write_bytes(gzip.compress(json.dumps(candidate,separators=(',',':')).encode(),mtime=0))
        report = check(path,args.workers)
        print(json.dumps(dict(original=str(PUBLISHED),face=witness,equality_rank=rank,regenerated=report),indent=2))
        with args.output.open('xb') as dest:
            dest.write(path.read_bytes())


if __name__ == '__main__':
    main()
