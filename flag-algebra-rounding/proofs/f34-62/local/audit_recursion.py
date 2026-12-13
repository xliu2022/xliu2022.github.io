"""Use symbolic differentiation and direct monomial interval bounds on the mass box."""
if not __debug__:raise RuntimeError('Enable Python assertions')
import json
from pathlib import Path
from itertools import combinations,product
from math import prod
from fractions import Fraction as F
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
def run():
    record=json.loads((ROOT/'certificates/recursion.json').read_text())
    L=s.symbols('L');a=s.symbols('x:6')
    A=360*s.prod(a[3:])*sum(a[i]*a[j]*(a[3+i]+a[3+j]) for i,j in combinations(range(3),2))
    full=A+L*sum(t**6 for t in a[:3]);B=s.Matrix(record['tangent_basis'])
    assert B.rank()==5 and B*s.ones(6,1)==s.zeros(5,1)
    factors=s.diag(*[s.Rational(w) for w in record['basis_scaling']])
    B=factors*B;H=B*s.hessian(full,a)*B.T
    Llo,Lhi=F(65031104299,10**12),F(650311043,10**10)
    poly=lambda t:6*t**6-9*t+1;r0=F(1,9);r1=F(2,9)
    al,ah=map(F,record['alpha_interval']);assert r0<al<ah<F(1,3) and poly(al)>0>poly(ah)
    l=480*al**2*(F(1,3)-ah)**3;h=480*ah**2*(F(1,3)-al)**3
    assert Llo<l<h<Lhi
    x=s.symbols('x');t=s.Rational(1,3)-x
    g=2160*x**2*t**4/(1-3*x**6)
    assert s.factor(s.diff(g,x)-1440*x*t**3*(6*x**6-9*x+1)/(1-3*x**6)**2)==0
    assert s.rem(s.expand(1-3*x**6-s.Rational(9,2)*t),6*x**6-9*x+1,x)==0
    rad=F(7,2000);center=[r0]*3+[r1]*3
    pol={}
    for i in range(5):
        for j in range(i+1):
            terms=s.Poly(s.expand(H[i,j]),*a,L).terms()
            pol[i,j]=[(ex[:6],ex[6],F(int(w.p),int(w.q))) for ex,w in terms]
    def bound(box):
        E={}
        for ij,terms in pol.items():
            lo=hi=F(0)
            for n,p,coef in terms:
                u=coef*Llo**p*prod(z[0]**v for z,v in zip(box,n));v=coef*Lhi**p*prod(z[1]**v for z,v in zip(box,n))
                lo+=min(u,v);hi+=max(u,v)
            E[ij]=lo,hi
        return min(-E[i,i][1]-sum(max(map(abs,E[max(i,j),min(i,j)])) for j in range(5) if j!=i) for i in range(5))
    stack=[([(v-rad,v+rad) for v in center],0)];best=F(100);leaves=0
    while stack:
        box,depth=stack.pop();margin=bound(box)
        if margin>0:best=min(best,margin);leaves+=1;continue
        assert depth<24
        j=max(range(6),key=lambda j:box[j][1]-box[j][0]);u,v=box[j];m=(u+v)/2
        stack.extend((box[:j]+[half]+box[j+1:],depth+1) for half in [(u,m),(m,v)])
    return dict(certified_boxes=leaves,minimum_diagonal_margin=str(best),density_inside_thresholds=True)
if __name__=='__main__':print(json.dumps(run(),indent=2))
