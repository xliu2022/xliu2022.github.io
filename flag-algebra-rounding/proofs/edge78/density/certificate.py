"""Evaluate an explicit flag sum of squares in a real quartic number field."""
import gzip
import json
from fractions import Fraction
from functools import lru_cache
from math import lcm
from pathlib import Path

import numpy as np
from sage.all import AA, QQ, ZZ, NumberField, PolynomialRing, matrix

ROOT = Path(__file__).resolve().parent
COUNT = 12346
ORDERS = 40320


def read_data():
    info = json.loads((ROOT/'certificate.json').read_bytes())
    bases = json.loads(gzip.decompress((ROOT/'basis.json.gz').read_bytes()))
    assert info['case']==78 and info['bits']==49 and info['poly']==[189,24,-26,-2,1]
    assert len(info['coordinates'])==len(info['corrections'])==38
    assert all(1<=len(v)<=4 for v in info['corrections'])
    assert len(bases)==len(info['reserve_exponents'])==170
    poly = PolynomialRing(QQ,'x')(info['poly'])
    assert poly.is_irreducible() and poly.is_monic() and poly.degree()==4
    lo,hi = map(QQ,info['interval'])
    theta, = [x for x,m in poly.roots(AA) if lo<x<hi]
    field = NumberField(poly,'b')
    return info,bases,field,theta


def reduce_polynomial(terms,poly):
    """The coefficients may be integers, host vectors, or integer matrices."""
    d = len(poly)-1
    for k in range(len(terms)-1,d-1,-1):
        z = terms[k]
        if z is None: continue
        for j,a in enumerate(poly[:-1]):
            if a:
                v = -a*z
                terms[k-d+j] = v if terms[k-d+j] is None else terms[k-d+j]+v
    return terms[:d]


def apply_counts(A,values):
    result = np.zeros(A.shape[0],dtype=object)
    nonempty = np.flatnonzero(np.diff(A.indptr))
    if len(nonempty):
        terms = A.data.astype(object)*values[A.indices]
        result[nonempty] = np.add.reduceat(terms,A.indptr[nonempty])
    return result


def unpack_basis(spec,den,degree):
    n = spec['n']
    piv,free,absent = [np.array(spec[key],dtype=int) for key in ('pivot','free','absent')]
    indices = np.r_[free,absent]
    assert sorted(np.r_[piv,indices].tolist())==list(range(n))
    T = np.zeros((n,len(indices),degree),dtype=object)
    T[indices,np.arange(len(indices)),0] = den
    @lru_cache(None)
    def entry(s):
        v = Fraction(s)*den
        assert v.denominator==1
        return v.numerator
    if len(piv) and len(free):
        assert len(spec['solve'])==len(piv)
        for i,row in zip(piv,spec['solve']):
            assert len(row)==len(free)
            for j,values in enumerate(row):
                assert len(values)<=degree
                for k,s in enumerate(values): T[i,j,k]=entry(s)
    else: assert not spec['solve']
    return T


def centered_gram(T,G,poly,den):
    """Pack the upper triangle of T G T^t modulo the defining polynomial."""
    n,d,degree = T.shape
    if n==d and np.array_equal(T[:,:,0],den*np.eye(n,dtype='i8')) and not np.any(T[:,:,1:]):
        return [den**2*G]+[None]*(degree-1)
    parts = {k:matrix(ZZ,T[:,:,k].tolist()) for k in range(degree) if np.any(T[:,:,k])}
    sums = [None]*(2*degree-1)
    for k,U in parts.items():
        first = U*G
        for j,V in parts.items():
            if j<k: continue
            v = first*V.transpose()
            if j!=k: v=v+v.transpose()
            sums[k+j] = v if sums[k+j] is None else sums[k+j]+v
    return reduce_polynomial(sums,poly)


def correction_column(A,T,i,j,poly,reserve):
    n,_,degree = T.shape
    if i>j or i<0 or j>=T.shape[1]: raise ValueError('bad Gram coordinate')
    a,b = np.triu_indices(n)
    left = np.any(T[:,i,:]!=0,axis=1)
    right = np.any(T[:,j,:]!=0,axis=1)
    use = left[a]&right[b]
    if i!=j: use|=right[a]&left[b]
    idx = np.flatnonzero(use)
    values = [np.zeros(len(idx),dtype=object) for _ in range(2*degree-1)]
    a,b = a[idx],b[idx]
    for k in range(degree):
        for l in range(degree):
            v = T[a,i,k]*T[b,j,l]
            if i!=j: v+=T[a,j,k]*T[b,i,l]
            values[k+l]+=v
    A = A[:,idx].tocsr()
    return np.column_stack([reserve*apply_counts(A,v) for v in reduce_polynomial(values,poly)])


def build_rows(info,bases,matrices,counts):
    """Return integer polynomials for the residual and all affine corrections."""
    assert len(matrices)==len(bases) and len(counts)==COUNT
    coords = [tuple(c) for c in info['coordinates']]
    assert len(set(coords))==len(coords) and all(0<=b<len(bases) for b,i,j in coords)
    poly = info['poly']
    degree = len(poly)-1
    den = lcm(*(Fraction(c).denominator for s in bases for row in s['solve']
                for entry in row for c in entry))
    scale = 1<<(2*info['bits'])
    U = ORDERS*scale*den**2
    target = list(map(Fraction,info['target']))
    assert len(target)==degree
    common = lcm(*(v.denominator for v in target))
    residual = np.tile(np.array([int(v*common)*U for v in target],dtype=object),(COUNT,1))
    residual[:,0]-=counts.astype(object)*((U//8)*common)
    columns = [None]*len(coords)
    with np.load(ROOT/'factors.npz',allow_pickle=False) as archive:
        assert set(archive.files)=={f'L{i}' for i in range(len(bases))}
        for b,(s,A) in enumerate(zip(bases,matrices)):
            T = unpack_basis(s,den,degree)
            n,d,_ = T.shape
            i,j = np.triu_indices(n)
            assert A.shape==(COUNT,len(i))
            L = archive[f'L{b}']
            assert L.shape==(d,d) and L.dtype.kind=='i'
            e = 2*info['bits']+info['reserve_exponents'][b]
            assert e>=0
            R = 1<<e
            if not d: continue
            factor = matrix(ZZ,L)
            G = factor*factor.transpose()+R*matrix.identity(ZZ,d)
            for h,M in enumerate(centered_gram(T,G,poly,den)):
                if M is None: continue
                v = np.array([int(x) for x in M.list()],dtype=object).reshape(n,n)[i,j]
                residual[:,h]-=common*apply_counts(A,v)
            for c,(block,u,v) in enumerate(coords):
                if b==block: columns[c]=correction_column(A,T,u,v,poly,R)
    assert all(v is not None for v in columns) and U%8==0
    return residual,columns,common,U


def corrected_slacks(info,R,columns,common,U,field,theta,limit=QQ(1)/1000000):
    poly = info['poly']
    polynomial = PolynomialRing(QQ,'x')
    corrections = [field([QQ(u) for u in v]) for v in info['corrections']]
    assert len(corrections)==len(columns)
    # Each term contributes at most |xi| to any absolute row sum of Delta.
    l1 = sum(abs(polynomial(v.list())(theta)) for v in corrections)
    assert l1 < limit < 1
    div = lcm(*(int(v.denominator()) for v in corrections))
    numer = R*div
    for m,xi in zip(columns,corrections):
        cs = [int(v*div) for v in xi.list()]
        sums = [np.zeros(COUNT,dtype=object) for _ in range(7)]
        for i,c in enumerate(cs):
            if c:
                for j in range(4): sums[i+j]+=c*m[:,j]
        numer-=common*np.column_stack(reduce_polynomial(sums,poly))
    return numer, U*common*div


def verify_signs(numer,den,info,theta):
    zero = np.flatnonzero(~np.any(numer!=0,axis=1))
    assert zero.tolist()==info['eq'] and len(zero)==40
    live = np.flatnonzero(np.any(numer!=0,axis=1))
    for bits in (160,320,640,1280,2560):
        scale = 1<<bits
        lower = [int((theta**i*scale).floor()) for i in range(4)]
        # Lower and upper endpoints for each theta^i, scaled by 2^bits.
        bound = sum(numer[live,j]*lower[j]+np.minimum(numer[live,j],0) for j in range(4))
        if min(bound)>0:
            return zero,QQ(int(min(bound)))/(den*scale),bits
    raise ArithmeticError('uncertified sign in the nonzero rows')
