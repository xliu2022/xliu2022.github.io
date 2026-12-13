"""Small exact checks used in the rigidity arguments. See proof.pdf for the graphon implications."""
from itertools import permutations
from math import prod
from pathlib import Path
import json
from sage.all import AA, QQ, PolynomialRing
from implicit import isolate, RIF
from models import algebraic_model

ROOT=Path(__file__).resolve().parent

def verify():
    result={}
    box,val,_=isolate(19);w=[*box,1-sum(box)]
    assert all(not (x-y).contains_zero() for i,x in enumerate(w) for y in w[:i])
    cycles=[(0,*p) for p in permutations(range(1,5)) if p[0]<p[-1]]
    assert len(cycles)==12
    def edge(seq):return 2*sum(w[i]*w[j] for i,j in zip(seq,seq[1:]+seq[:1]))
    natural=tuple(range(5));gap=min(abs(edge(c)-edge(natural)).lower() for c in cycles if c!=natural)
    assert gap>0
    result['19']=dict(masses=[float(z.center()) for z in w],inequivalent_orders=12,
                      density=float(val.center()),edge_density_separation_lower=float(gap)*.9999)
    box,val,_=isolate(23);x,p,q=box
    assert 0<(x*p/2).upper()<((1-x)*q/2).lower()<1
    result['23']=dict(component_masses=[float(x.center()),float((1-x).center())],balanced_cross_probabilities=[float(p.center()),float(q.center())],density=float(val.center()))
    H,alpha,val,_,_=algebraic_model(67);a=H.gen();r=PolynomialRing(QQ,'x');real=lambda v:r(v.list())(alpha)
    b=(42*a**4-158*a**3+566*a**2-775*a+270)/72;c=QQ(1)/2-b
    dc,di=2*b+c*a,c+b*a
    assert 0<real(di)<real(dc)<1 and 0<real(b)<QQ(1)/2
    result['67']=dict(masses=list(map(float,map(real,[b,b,c,c]))),cross_probability=float(alpha),
                      degrees=list(map(float,map(real,[dc,di]))),density=float(real(val)))
    return result

if __name__=='__main__': print(json.dumps(verify(),indent=2))
