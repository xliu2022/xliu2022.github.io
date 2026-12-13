"""Certified real root frames, polynomial dependencies and extremal marginal tests."""
from collections import Counter
from functools import lru_cache
from math import comb, prod
import numpy as np
from scipy.linalg import qr
from sage.all import QQ, ZZ, PolynomialRing, RealBallField, matrix
from conditional import conditional
from counts import Catalogue, catalogue_terms
from implicit import RIF, density, isolate
from face import four_point_counts

BALL=RealBallField(620)

def factors(k,v):
    if k==19:return (*v,1-sum(v)),(1,1,1,1)
    x,p,q=v
    return (x/2,(1-x)/2),(p,1-p,q,1-q)

def monomial(ss,ex,mass,prob):
    return prod(x**j for x,j in zip(mass,ss))*prod(x**j for x,j in zip(prob,ex))

def model_check(k,work,info,target,meta):
    box,ell,_=isolate(k);d=len(box);terms,support=catalogue_terms(k,Catalogue(work))
    eq=support[8];assert eq==info['eq'] and len(set(info['rows']))==len(info['rows']) and set(info['rows'])<=set(eq)
    ring=PolynomialRing(QQ,'x',d);v=ring.gens();mass,prob=factors(k,v)
    W=[[RIF(0) for j in range(d+1)] for h in eq];index={h:i for i,h in enumerate(eq)}
    total=ring.zero();induced=ring.zero()
    for (ss,ex,sub),freq in terms[8].items():
        assert not sub
        pol=ring(monomial(ss,ex,mass,prob))
        total+=sum(freq.values())*pol
        induced+=sum(c*int(target[h]) for h,c in freq.items())*pol
        vals=[pol(*box),*[pol.derivative(t)(*box) for t in v]]
        for h,c in freq.items():
            i=index[h]
            for j,t in enumerate(vals):W[i][j]+=c*t
    assert total==1 and induced==28*density(k,v)
    W=matrix(RIF,W);assert all(x.lower()>0 for x in W.column(0))
    omit=[index[h] for h in sorted(set(eq)-set(info['rows']))]
    assert len(omit)==d+1 and not W[omit,:].det().contains_zero()
    four=matrix(ZZ,four_point_counts(eq,meta));marg=four.T.change_ring(RIF)*W
    proposed=qr(np.asarray([[float(x.center()) for x in row] for row in marg],dtype=float).T,pivoting=True,mode='economic')[2][:d+1].tolist()
    if not marg[proposed,:].det().contains_zero(): return box,ell,True
    return box,ell,False

def normalized_polynomial(k,ss,ex):
    if k==19:return {ss[:4]:1}
    e,f,g,h=ex
    return {(ss[0],e+i,g+j):comb(f,i)*comb(h,j)*(-1)**(i+j) for i in range(f+1) for j in range(h+1)}

def prove_rank(k,D,live,nr,rk,syz,box):
    left=syz['side']=='left';assert left or syz['side']=='right'
    indices={h:i for i,h in enumerate(live)};M={}
    for i,row in enumerate(D):
        for (ss,ex,h),n in row:
            j=indices[h];a,b=(i,j) if left else (j,i)
            for exp,v in normalized_polynomial(k,ss,ex).items():
                M.setdefault(a,Counter())[b,exp]+=v*n
    if k==19:z=[x/(1-sum(box)) for x in box]
    else:z=[box[0]/(1-box[0]),*box[1:]]
    mons=syz['monomials']
    assert all(len(m)==len(z) and all(isinstance(q,int) and q>=0 for q in m) for m in mons)
    weights=[prod(x**j for x,j in zip(z,m)) for m in mons]
    size=nr if left else len(live);cols=syz['cols'];rel=syz['relations']
    assert len(cols)==len(rel)==size-rk and sorted(set(cols))==sorted(cols) and all(0<=u<size for u in cols)
    mat=[]
    for row in rel:
        val=[RIF(0)]*size;ident=Counter()
        for a,j,c in row:
            assert 0<=a<size and 0<=j<len(mons)
            c=int(c);val[a]+=c*weights[j]
            for (b,exp),v in M[a].items():
                key=b,tuple(x+y for x,y in zip(mons[j],exp));ident[key]+=c*v
        assert all(v==0 for v in ident.values());mat.append([val[q] for q in cols])
    mat=[[x/RIF(max(abs(v).upper() for v in row).exact_rational()) for x in row] for row in mat]
    assert not RIF(matrix(BALL,mat).det()).contains_zero()

def implicit_basis(k,box,meta,spec,scale):
    n=meta['n'];assert spec['n']==n
    D=conditional(k,meta);live=sorted({key[2] for row in D for key,c in row})
    pr,free,absent=[spec[key] for key in ('pivot','free','absent')]
    assert sorted(pr+free)==live and sorted(live+absent)==list(range(n))
    inds=free+absent;B=np.zeros((n,len(inds)),dtype=object);B[inds,np.arange(len(inds))]=scale
    if meta['t']==0:assert n==11 and len(pr)==1 and len(inds)==10
    if not free:return B
    selected=spec['rows'];r=len(pr);nr=len(D)
    assert len(selected)==r and len(set(selected))==r and all(0<=i<nr for i in selected)
    if r<min(nr,len(live)):prove_rank(k,D,live,nr,r,spec['syzygy'],box)
    assert r<=min(nr,len(live))
    mass,prob=factors(k,[BALL(z) for z in box])
    @lru_cache(None)
    def term(ss,ex):return monomial(ss,ex,mass,prob)
    index={h:i for i,h in enumerate(pr+free)}
    C=matrix(BALL,r,len(live))
    for i,rowidx in enumerate(selected):
        for (ss,ex,h),c in D[rowidx]:C[i,index[h]]+=c*term(ss,ex)
    # Arb's inverse encloses the mathematical inverse or fails to certify it.
    inv=C[:,:r].inverse();T=-inv*C[:,r:]
    for i,h in enumerate(pr):
        for j in range(len(free)):
            val=RIF(T[i,j])*scale
            number=int(val.center().round());assert abs(val-number).upper()<=1
            B[h,j]=number
    return B
