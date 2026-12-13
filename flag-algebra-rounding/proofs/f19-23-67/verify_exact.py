"""Reconstruct the algebraic sharp certificates using integer error bounds.

The floating-point arrays only propose a preconditioner; every acceptance
test uses integer, rational or real-algebraic arithmetic.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from sage.all import QQ, ZZ, AA, RealIntervalField, matrix, vector
from sharp_model import construction
from products import BLOCKS, CASES, ROOT, generate

SCALE = 1 << 150
RIF = RealIntervalField(430)

def fixed(value):
    number = ZZ(value.center().round())
    assert (value - number).abs().upper() <= 1
    return int(number)

def apply_integer(a, x):
    ans = np.zeros(a.shape[0],dtype=object)
    used = np.flatnonzero(np.diff(a.indptr))
    if len(used):
        ans[used] = np.add.reduceat(a.data.astype(object)*x[a.indices],a.indptr[used])
    return ans

def weighted_columns(a, coeff):
    # Multiplicity sum in a column is at most 40320*12346. A 23-bit limb
    # times this sum fits in signed int64.
    assert np.max(np.asarray(a.sum(axis=0))) <= 40320*12346
    r=a.T.tocsr(); mag=abs(coeff); signs=np.sign(coeff)
    out=np.zeros((r.shape[0],coeff.shape[1]),dtype=object);shift=0
    while np.any(mag):
        limb=((mag % (1<<23))*signs).astype('i8')
        out+=(r@limb).astype(object)*(1<<shift)
        mag=mag//(1<<23);shift+=23
    return out

def verify_basis(a, eq, weights, block, spec, poly, root_interval):
    n=block['n'];assert n==spec['n']
    piv,free,absent=(np.array(spec[key],dtype=int) for key in ('pivot','free','absent'))
    assert sorted(np.r_[piv,free,absent].tolist())==list(range(n))
    degree=len(poly)-1; i,j=np.triu_indices(n)
    g=weighted_columns(a[eq],weights)
    nz=np.flatnonzero(np.any(g!=0,axis=1))
    live=np.union1d(i[nz],j[nz]);assert not np.intersect1d(live,absent).size
    d=len(free)+len(absent); B=np.zeros((n,d),dtype=object)
    B[np.r_[free,absent],np.arange(d)]=SCALE
    if not len(free) or not len(piv):
        if len(free):assert not np.intersect1d(live,free).size
        return B
    raw=spec['solve'];assert len(raw)==len(piv) and all(len(row)==len(free) for row in raw)
    @lru_cache(None)
    def parse(v):
        assert len(v)<=degree
        cs=[QQ(x) for x in v]+[QQ(0)]*(degree-len(v))
        interval=RIF(0)
        for c in reversed(cs):interval=interval*root_interval+RIF(c)
        return tuple(cs),fixed(interval*SCALE)
    entries=[]
    for u,row in enumerate(raw):
        for v,coeff in enumerate(row):
            cs,num=parse(tuple(coeff));entries.append(cs);B[piv[u],v]=num
    qden=math.lcm(*(int(x.denominator()) for row in entries for x in row))
    T=[matrix(ZZ,len(piv),len(free),[ZZ(row[k]*qden) for row in entries]) for k in range(degree)]
    all_live=np.r_[piv,free]
    h=np.zeros((n,n,degree),dtype=object)
    h[i[nz],j[nz],:]=h[j[nz],i[nz],:]=g[nz]*np.where(i[nz]==j[nz],2,1)[:,None]
    moments=[matrix(ZZ,h[np.ix_(all_live,all_live,[k])][:,:,0].tolist()) for k in range(degree)]
    # Polynomial matrix product P(theta)*E(theta), cleared of denominators.
    terms = [matrix(ZZ,len(all_live),len(free)) for _ in range(2*degree-1)]
    for k,M in enumerate(moments):
        terms[k] += qden*M[:,len(piv):]
        for h0,T0 in enumerate(T):
            if not T0.is_zero():terms[k+h0]+=M[:,:len(piv)]*T0
    assert poly[-1]==1
    for k in reversed(range(degree,len(terms))):
        for j,v in enumerate(poly[:-1]):
            if v:terms[k-degree+j]-=v*terms[k]
    assert all(v.is_zero() for v in terms[:degree])
    return B

def rational_inf(m):
    return max((sum(abs(x) for x in row) for row in m.rows()),default=0)

def check(case, directory, matrices, target):
    folder=ROOT/f'F{case}-exact';info=json.loads((folder/'certificate.json').read_text())
    assert info['case']==case
    blocks=json.loads(gzip.decompress((folder/'basis.json.gz').read_bytes()))
    assert len(blocks)==len(BLOCKS)==len(matrices)==len(info['reserve_exponents'])
    implicit=case in (19,23)
    if implicit:
        from implicit_check import model_check,implicit_basis
        box,ell,face_full=model_check(case,directory,info,target,BLOCKS[-1])
        assert face_full
    else:
        theta,weights=construction(case,directory,info,target);ti=RIF(theta);ell=RIF(0)
        for c in reversed(info['target']):ell=ell*ti+RIF(QQ(c))
    eq=np.array(info['eq'],dtype=int);rows=np.array(info['rows'],dtype=int);rank=len(rows)
    U=1<<(2*info['bits']);N=40320*SCALE*SCALE*U
    bnum=fixed(ell*SCALE)*(N//SCALE)-target.astype(object)*(N//28)
    cols=info['coordinates'];assert len(cols)==rank and len(set(map(tuple,cols)))==rank
    byblock=defaultdict(list)
    for col,(k,i,j) in enumerate(cols):
        assert 0<=k<len(blocks)
        byblock[k].append((col,i,j))
    cnum=np.zeros((rank,rank),dtype=object);sparse_cols=[None]*rank
    error_base=QQ(1)/SCALE;error_matrix=QQ(0)
    with np.load(folder/'factors.npz',allow_pickle=False) as factors:
        assert set(factors.files)=={f'L{k}' for k in range(len(blocks))}
        for k,(spec,meta,a) in enumerate(zip(blocks,BLOCKS,matrices)):
            B=(implicit_basis(case,box,meta,spec,SCALE) if implicit else verify_basis(a,eq,weights,meta,spec,info['poly'],ti))
            n,d=B.shape;arr=factors[f'L{k}']
            assert arr.shape==(d,d) and arr.dtype.kind=='i'
            if not d:
                assert not byblock[k]
                continue
            L=matrix(ZZ,arr);T=matrix(ZZ,B.tolist())
            r=ZZ(2)**(2*info['bits']+info['reserve_exponents'][k])
            assert r>0 and r in ZZ
            r=int(r);rho=QQ(r)/U
            C=T*L;gram=C*C.T+r*(T*T.T)
            i0,j0=np.triu_indices(n)
            packed=np.array([int(v) for v in gram.list()],dtype=object).reshape((n,n))[i0,j0]
            bnum-=apply_integer(a,packed)
            largest=int(np.max(abs(B),initial=0))
            # max |G_ab| <= max diagonal(G) for the inner positive Gram.
            maxdiag=QQ(max(map(int,(L*L.T).diagonal()))+r)/U
            unit_error=QQ(2*largest+1)/(SCALE*SCALE)
            error_base+=d*d*maxdiag*unit_error
            if byblock[k]:csc=a.tocsc()
            for col,i,j in byblock[k]:
                assert 0<=i<=j<d
                v=B[i0,i]*B[j0,j]
                if i!=j:v+=B[i0,j]*B[j0,i]
                ids=np.flatnonzero(v);vals=apply_integer(csc[:,ids].tocsr(),v[ids]*r)
                cnum[:,col]=vals[rows];pos=np.flatnonzero(vals);sparse_cols[col]=(pos,vals[pos])
                error_matrix+=2*rho*unit_error
    # An exact rational approximate inverse. It is permitted to round its proposed entries.
    bscale=1<<84
    with np.load(folder/'inverse.npz',allow_pickle=False) as archive:
        inv=archive['B'];assert inv.shape==(rank,rank) and np.isfinite(inv).all()
        z=matrix(ZZ,rank,rank,[int(round(math.ldexp(float(x),84))) for x in inv.flat])
    cn=matrix(ZZ,cnum.tolist());mid_den=bscale*N
    defect=QQ(rational_inf(z*cn-mid_den*matrix.identity(ZZ,rank)))/mid_den
    inv_norm=QQ(rational_inf(z))/bscale
    q=defect+inv_norm*error_matrix
    assert 0<=q<1
    mid=z*vector(ZZ,bnum[rows].tolist());mid_max=QQ(max(abs(x) for x in mid))/mid_den
    radius=(inv_norm*error_base+q*mid_max)/(1-q)
    assert rank*(mid_max+radius)<1  # strict diagonal dominance inside every block
    shift=np.zeros(len(target),dtype=object);loads=np.zeros(len(target),dtype=object)
    for x,(ids,vec) in zip(mid,sparse_cols):
        shift[ids]+=vec*int(x);loads[ids]+=abs(vec)
    pos=np.setdiff1d(np.arange(len(target)),eq)
    # Include both interval errors, including the column errors at the midpoint.
    raw=bnum[pos]*int(mid_den)-shift[pos]
    uniform=error_base+error_matrix*(mid_max+radius)
    # Integer comparison with one common denominator; no floating point decisions.
    rn,rd=map(int,(radius.numerator(),radius.denominator()))
    un,ud=map(int,(uniform.numerator(),uniform.denominator()))
    margin_numer=raw*(rd*ud)-loads[pos]*int(mid_den)*(rn*ud)-N*int(mid_den)*rd*un
    minimum=int(min(margin_numer));assert minimum>0,(case,float(QQ(minimum)/(N*mid_den*rd*ud)))
    margin=QQ(minimum)/(N*mid_den*rd*ud)
    print('verified exact',case,len(eq),rank,'strict margin',float(margin),flush=True)
    rational=lambda v:str(QQ(v))
    return {'case':case,'model':('isolated stationary point' if implicit else info['poly']),'root_interval':info.get('interval'),
            'density_coefficients_low_to_high':info.get('target'),'full_marginal_rank':face_full if implicit else None,'gallery':len(target),'tight':len(eq),
            'strict':len(pos),'correction_rank':rank,'contraction_upper':rational(q),
            'relative_correction_bound':rational(mid_max+radius),'strict_margin_lower':rational(margin),
            'approx':float(ell.center()),'gap':'0'}

def launch(k):
    report=check(k,work,matrices,targets[CASES.index(k)])
    if k==67:
        from face import face_rank
        report['extremal_face']=face_rank(k,matrices)
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cases',type=int,nargs='+',default=[19,67,23])
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--threads',type=int,default=12)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        work=Path(tmp);matrices,targets=generate(work,args.threads)
        with ProcessPoolExecutor(args.jobs) as pool:result=list(pool.map(launch,args.cases))
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
