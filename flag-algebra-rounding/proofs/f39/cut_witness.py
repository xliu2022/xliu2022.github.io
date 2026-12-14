"""Detect a constrained erroneous pair using only additional vertices from the core."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
from detectors import P4,CLAW,WHEEL
from five_parts import masks

def counting_tables():
    four=np.zeros((5,5,4,4),dtype='i8')
    five=np.zeros((5,5,4,4,4),dtype='i8')
    for i,j in product(range(5),repeat=2):
        if i==j==4:continue
        for k,l in product(range(4),repeat=2):
            _,g=masks((i,j,k,l))
            four[i,j,k,l]=10*int((g^1) in P4)+7*int((g^1) in CLAW)
            for h in range(4):
                _,g=masks((i,j,k,l,h))
                five[i,j,k,l,h]=2*int((g^1) in WHEEL)
    return four,five

def detection_margin(tables,lo,hi,bounds,eps,S):
    four,five=tables
    # Use an outward mass mesh to keep the cubic integer products below 2^63.
    K=10000
    x=np.array([i*K//S for i in lo[:4]],dtype='i8')
    X=np.array([-((-i*K)//S) for i in hi[:4]],dtype='i8')
    assert int(X.max())**3*4**3*2<2**63
    b4=np.einsum('ijkl,k,l->ij',four,x,x)
    b5=np.einsum('ijklh,k,l,h->ij',five,x,x,x)
    hit4=np.einsum('ijkl,l->ijk',four,X).max(axis=2)
    hit5=np.einsum('ijklh,l,h->ijk',five,X,X).max(axis=2)
    d=bounds[1:]+bounds[:1]
    a=1-Q(lo[4],S)
    result=[]
    for i in range(5):
        for j in range(i,5):
            if i==j==4:continue
            h=d[i]+d[j]
            q4=Q(int(b4[i,j]),K*K)-2*h*Q(int(hit4[i,j]),K)-10*eps
            q5=Q(int(b5[i,j]),K**3)-3*h*Q(int(hit5[i,j]),K*K)-6*a*eps
            result.append(6*max(q4,0)+10*max(q5,0))
    return min(result)
