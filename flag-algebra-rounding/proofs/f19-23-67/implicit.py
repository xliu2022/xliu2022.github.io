"""Isolate the two stationary templates with rational intervals and a contraction test."""
from functools import lru_cache
from sage.all import QQ, RealField, RealIntervalField, PolynomialRing, matrix, vector, identity_matrix
from math import prod
RIF=RealIntervalField(650)
RF=RealField(650)

def density(k,variables):
    if k==19:
        b=[*variables,1-sum(variables)]
        return 120*sum(prod(b[(i+j)%5] for j in range(4))*(b[i]**2+b[(i+3)%5]**2) for i in range(5))
    x,p,q=variables
    h=lambda t:15*t**5*(1-t)/4
    f=lambda t:45*t**5*(1-t)**3*(2-t)/4
    return x**6*f(p)+(1-x)**6*f(q)+6*x**5*(1-x)*h(p)+6*(1-x)**5*x*h(q)

@lru_cache(None)
def isolate(k):
    initial={19:['.3950724003','.1141192901','.1893025335','.2180493226'],
             23:['.146063467','.8325025367','.7968129023']}[k]
    d=len(initial);ring=PolynomialRing(QQ,'v',d);f=density(k,list(ring.gens()))
    g=[f.derivative(v) for v in ring.gens()]
    h=[[v.derivative(z) for z in ring.gens()] for v in g]
    def values(q,X):return q(*X)
    def jacobian(field,X):return matrix(field,[[values(q,X) for q in row] for row in h])
    x=vector(RF,[RF(a) for a in initial])
    for _ in range(6):
        x-=jacobian(RF,x).solve_right(vector(RF,[values(q,x) for q in g]))
    mid=[QQ(z.exact_rational()) for z in x];rad=QQ(1)/2**490
    box=[RIF(z-rad,z+rad) for z in mid];center=vector(RIF,mid)
    C=jacobian(RF,x).inverse().apply_map(lambda v:QQ(v.exact_rational()),QQ)
    R=identity_matrix(RIF,d)-C.change_ring(RIF)*jacobian(RIF,box)
    lips=max(sum(abs(q).upper() for q in row) for row in R.rows())
    step=C.change_ring(RIF)*vector(RIF,[values(q,center) for q in g])
    assert lips<1 and max(abs(z).upper() for z in step)+lips*rad<rad
    H=-jacobian(RIF,box); mins=[H[:i,:i].det() for i in range(1,d+1)]
    assert all(m.lower()>0 for m in mins)
    assert all(z.lower()>0 and z.upper()<1 for z in box)
    if k==19:assert sum(box).upper()<1
    return box,values(f,box),mins

if __name__=='__main__':
    for k in (19,23):
        box,val,mins=isolate(k)
        print(k, [float(v.center()) for v in box],float(val.center()),[float(v.center()) for v in mins])
