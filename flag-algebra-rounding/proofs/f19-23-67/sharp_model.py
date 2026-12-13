"""Recompute the model and tangent identities that force the omitted equality rows."""
from functools import lru_cache
from math import lcm
import numpy as np
from sage.all import AA, QQ, PolynomialRing, matrix, vector
from counts import Catalogue, catalogue_terms
from models import algebraic_model, symmetric_monomial


def construction(case, directory, info, target_counts):
    H, actual_root, target, monomial, _ = algebraic_model(case)
    a=H.gen()
    ring=PolynomialRing(QQ,'z')
    coefficients=ring(info['poly'])
    lo,hi=map(QQ,info['interval'])
    theta,=[v for v,e in coefficients.roots(AA) if lo<v<hi]
    generator,=[v for v,m in coefficients.change_ring(H).roots() if ring(v.list())(actual_root)==theta]
    assert ring([QQ(x) for x in info['target']])(generator)==target
    terms,support=catalogue_terms(case,Catalogue(directory))
    assert support[8]==info['eq']
    if case==67:
        b=(42*a**4-158*a**3+566*a**2-775*a+270)/72
        assert 0<ring(b.list())(actual_root)<QQ(1)/2 and 0<actual_root<1
        def tangent(ss,ex):
            w=monomial(ss,ex)
            return (w,w*(ss[0]/b-ss[1]/(QQ(1)/2-b)),w*(ex[0]/a-ex[1]/(1-a)))
    elif case==39:
        u=QQ(1)/6;v=(4-a)/6
        @lru_cache(None)
        def pair(i,j):
            return ring(symmetric_monomial(i,j,ring.gen()))
        def difference(i,j):
            z0,z1=H(0),H(1)
            for _ in range(abs(i-j)):z0,z1=z1,z1-v*z0
            return ((i>j)-(i<j))*v**min(i,j)*z0/2
        def tangent(ss,ex):
            x,y,c,d,e,f=ss
            P,A,B=pair(x,y),pair(c,d),pair(e,f)
            t1=A.derivative()(u)*B(u);t2=A(u)*B.derivative()(u)
            return tuple(val/2**(x+y) for val in (P(v)*A(u)*B(u),P.derivative()(v)*A(u)*B(u),
                         P(v)*(t1+t2),difference(x,y)*(t1-t2)))
    else: raise ValueError(case)
    table={}
    for (ss,ex,subs),freq in terms[8].items():
        assert not subs
        values=vector(H,tangent(ss,ex))
        for h,count in freq.items():
            table[h]=table.get(h,vector(H,len(values)))+count*values
    eq=info['eq'];W=matrix(H,[table[h] for h in eq])
    assert all(ring(w.list())(actual_root)>0 for w in W.column(0))
    assert list(vector(H,[1]*len(eq))*W)==[1]+[0]*(W.ncols()-1)
    counts=vector(H,[int(target_counts[h]) for h in eq])
    assert list(counts*W/28)==[target]+[0]*(W.ncols()-1)
    omit=sorted(set(eq)-set(info['rows']))
    assert len(set(info['rows']))==len(info['rows']) and set(info['rows'])<=set(eq)
    assert W[[eq.index(h) for h in omit],:].det()!=0
    powers=matrix(QQ,[(generator**j).list() for j in range(coefficients.degree())]).T
    weights=matrix(QQ,[w.list() for w in W.column(0)]).T
    reduced=powers.solve_right(weights)
    assert powers*reduced==weights
    integer=reduced*reduced.denominator()
    return theta,np.array([int(x) for x in integer.T.list()],dtype=object).reshape(len(eq),coefficients.degree())
