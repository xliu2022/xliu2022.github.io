"""Check the polynomial identities, the occupation count, and root isolation."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from collections import Counter
from decimal import Decimal,localcontext
import json
from sympy import symbols,expand,factor,Poly
def run():
    b,c,s,z,x=symbols('b c s z x')
    D=1-s**6+6*s**4*z-9*s**2*z**2+2*z**3
    assert expand(D.subs({s:b+c,z:b*c})-(1-b**6-c**6))==0
    assert expand(D-z*D.diff(z)-(1-s**6+9*s**2*z**2-4*z**3))==0
    # Rational function derivative after symmetry.
    half=F(1,2);Q=180*x**2*(half-x)**4/(1-2*x**6)
    pol=4*x**6-6*x+1
    assert factor(Q.diff(x)-180*x*(half-x)**3*pol/(1-2*x**6)**2)==0
    assert Poly(1-2*x**6-3*(half-x),x).rem(Poly(pol,x)).is_zero
    f=lambda u:4*u**6-6*u+1
    l,h=F(1,6),F(167,1000);assert f(l)>0>f(h)
    for _ in range(105):
        m=(l+h)/2
        if f(m)>0:l=m
        else:h=m
    L_low=60*l*l*(half-h)**3;L_high=60*h*h*(half-l)**3
    assert F(61731041963,10**12)<L_low<L_high<F(61731041964,10**12)
    old=F(171179343610067957002066570677,2772985687999251815774038261760)
    assert F(17,10**9)<old-L_high<old-L_low<F(18,10**9)
    # A canonical graph on six vertices with all external edges correct has
    # exactly two mixed, oriented placements of the fixed labelled model.
    mask={(0,1),(0,3),(0,4),(1,2),(1,5)}
    hist=Counter()
    for t in product(range(4),repeat=6):
        allowed=all(((i,j) in mask)==(abs(t[i]-t[j])==1)
                    for i,j in combinations(range(6),2) if t[i]!=t[j] or t[i] in (0,3))
        if allowed:hist[tuple(t.count(i) for i in range(4))]+=1
    assert hist=={(2,1,1,2):2,(0,6,0,0):1,(0,0,6,0):1}
    def approx(q):
        with localcontext() as ct:
            ct.prec=21;return str(Decimal(q.numerator)/Decimal(q.denominator))
    return dict(polynomial='4*x^6-6*x+1',alpha_interval=[str(l),str(h)],
                density_interval=[str(L_low),str(L_high)],alpha_decimal=approx((h+l)/2),
                density_decimal=approx((L_low+L_high)/2),previous_upper_gap=approx(old-(L_low+L_high)/2),
                tail_pair_factor_decimal=approx(2*l*h),zero_placements={'top':2,'B':1,'C':1})
if __name__=='__main__':print(json.dumps(run(),indent=2))
