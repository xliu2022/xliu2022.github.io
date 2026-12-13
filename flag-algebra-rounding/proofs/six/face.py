"""Prove uniqueness of the extremal eight-point distribution by a modular rank test."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, prime_range

ROOT=Path(__file__).resolve().parent
DENSITY=ROOT/'density'
sys.path.insert(0,str(DENSITY))
from products import BLOCKS


def read_certificate(case):
    folder=DENSITY/f'F{case}-exact'
    info=json.loads((folder/'certificate.json').read_bytes())
    if case!=41:
        bases=json.loads(gzip.decompress((folder/'basis.json.gz').read_bytes()))
        return folder,info,bases
    assert BLOCKS==json.loads(gzip.decompress((folder/'flags.json.gz').read_bytes()))
    names=(DENSITY/'hosts.g6').read_text().splitlines()
    rows=gzip.decompress((folder/'slacks.txt.gz').read_bytes()).decode().splitlines()
    assert len(rows)==len(names) and (folder/'hosts.g6').read_text().splitlines()==names
    eq=[]
    for i,(row,name) in enumerate(zip(rows,names)):
        graph,a,b=row.split()
        assert graph==name
        if int(a)==int(b)==0: eq.append(i)
    return folder,dict(eq=eq,poly=[-10,0,1],coordinates=[c[:3] for c in info['corrections']]),None


def reduction(info,bases):
    polynomial=PolynomialRing(QQ,'t')(info['poly'])
    assert polynomial.is_monic() and polynomial.is_irreducible()
    denominators=set()
    if bases is not None:
        for block in bases:
            for row in block['solve']:
                for poly in row: denominators.update(Fraction(c).denominator for c in poly)
    for prime in reversed(list(prime_range(64000,65522))):
        prime=int(prime)
        if any(v%prime==0 for v in denominators):continue
        ff=GF(prime);ring=PolynomialRing(ff,'t')
        roots=ring(info['poly']).roots()
        if roots:return prime,int(roots[0][0])
    raise ArithmeticError('No good degree-one reduction found.')


def reduce_basis(case,folder,b,bases,prime,root):
    if case==41:
        with np.load(folder/'factors.npz',allow_pickle=False) as archive:
            rational=archive[f'E{b}'].astype('i8')%prime
            radical=archive[f'F{b}'].astype('i8')%prime
            return (rational+root*radical)%prime
    spec=bases[b];n=spec['n'];indices=spec['free']+spec['absent']
    E=np.zeros((n,len(indices)),dtype='i8')
    E[indices,np.arange(len(indices))]=1
    @lru_cache(None)
    def coefficient(values):
        a=0
        for v in reversed(values):
            q=Fraction(v);a=(a*root+q.numerator*pow(q.denominator,-1,prime))%prime
        return a
    for i,row in zip(spec['pivot'],spec['solve']):
        for j,values in enumerate(row):E[i,j]=coefficient(tuple(values))
    return E


def four_point_counts(support, meta):
    """Count four-subsets directly as a cross-check on the empty flag block."""
    graphs=(DENSITY/'hosts.g6').read_bytes().splitlines()
    subsets=[[comb(v,2)+u for j,v in enumerate(xs) for u in xs[:j]]
             for xs in combinations(range(8),4)]
    counts=np.zeros((len(support),11),dtype='i8')
    for row,h in enumerate(support):
        graph=graphs[h]
        bits=[((graph[1+i//6]-63)>>(5-i%6))&1 for i in range(28)]
        for indices in subsets:
            mask=sum(bits[u]<<i for i,u in enumerate(indices))
            counts[row,meta['flag'][mask]]+=1
    return counts


def face_rank(case,matrices):
    folder,info,bases=read_certificate(case)
    support=info['eq']
    assert support==sorted(set(support))
    prime,root=reduction(info,bases)
    ff=GF(prime)
    coordinates=defaultdict(list)
    for b,i,j in info['coordinates']:coordinates[b].append((i,j))
    cols=[];empty_rank=None
    for b,(meta,matrix_block) in enumerate(zip(BLOCKS,matrices)):
        empty=meta['t']==0
        if not coordinates[b] and not empty:continue
        E=reduce_basis(case,folder,b,bases,prime,root)
        n=meta['n'];assert E.shape[0]==n
        B=matrix_block[support].tocsr()
        assert 0<=B.data.min() and int(B.sum(axis=1).max())<=40320
        ids,remap=np.unique(B.indices,return_inverse=True)
        from scipy.sparse import csr_matrix
        B=csr_matrix((B.data,remap,B.indptr),shape=(len(support),len(ids)))
        i,j=np.triu_indices(n);I=i[ids];J=j[ids]
        if empty:
            assert n==11 and E.shape==(11,10)
            empty_rank=int(matrix(ff,E).rank());assert empty_rank==10
            # Count each flag once as the left tail and once as the right tail.
            flags=np.arange(n)
            first=(I[:,None]==flags).astype('i8')+(J[:,None]==flags)
            marginal=B@first
            assert np.array_equal(marginal,2*factorial(4)**2*four_point_counts(support,meta))
            marginal=marginal%prime
        coords=coordinates[b]
        for start in range(0,len(coords),30):
            ix,jx=np.array(coords[start:start+30],dtype='i4').T
            terms=E[I[:,None],ix]*E[J[:,None],jx]
            terms+=E[I[:,None],jx]*E[J[:,None],ix]*(ix!=jx)
            cols.append((B@(terms%prime))%prime)
    base=np.column_stack(cols)
    C=matrix(ff,base);r0=int(C.rank())
    R=matrix(ff,np.column_stack([base,marginal]))
    rank=int(R.rank())
    print('Ranks',case,len(support),r0,rank,'prime',prime,'root',root,flush=True)
    assert rank==len(support)
    return dict(support=len(support),gram_coordinate_rank=r0,with_four_point_marginals=rank,
                prime=prime,field_generator_mod_prime=root,empty_rank=empty_rank)
