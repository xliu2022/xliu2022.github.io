"""Check the algebraic optimum by polynomial identities and rational bounds."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import isqrt

def verify():
    # q and d are the two densities inside the iterated balanced pentagon.
    q,d=F(1,26),F(3,20306)
    assert q==F(120,5**5)+F(5,5**5)*q
    assert d==F(5,5**6)*d+6*5*F(1,5)**5*F(2,5)*q
    def derivative(a):return 4683*a*a-6239*a+778
    def optimum(a):return d*(1+778*a-1561*a**3)
    # Both polynomial identities have degree at most six in b.
    for j in range(7):
        b=F(j,6);z=1-b;a=b*z
        val=d*(b**6+z**6)+6*q*(b**5*z+z**5*b)
        assert val==d*(1+1556*a-6239*a*a+3122*a**3)
        assert val-optimum(a)==a*d*derivative(a)
    assert (2*778,-2*6239,2*4683)==(1556,-2*6239,3*3122)
    l,r=F(0),F(1,4)
    assert derivative(l)>0>derivative(r) and 2*4683*r<6239
    for _ in range(100):
        m=(l+r)/2
        if derivative(m)>0:l=m
        else:r=m
    assert derivative(l)>0>=derivative(r)
    # optimum is increasing on this interval. Enclose beta from below.
    assert 778>3*1561*r*r
    scale=10**24
    b=(1+F(isqrt(int((1-4*r)*scale**2)),scale))/2
    assert F(832783536,10**9)<b and (2*b-1)**2<=1-4*r<1-4*l<(2*F(832783538,10**9)-1)**2
    t=6*(1-b)/b
    U=F(json.loads((Path(__file__).resolve().parents[1]/'certificates/base-verified.json').read_text())['upper'])
    assert F(1553113928107,10**14)<optimum(l)<optimum(r)<U<F(155317469455,10**13)
    assert (U-optimum(l))/b**6<F(1822,10**9)
    assert (U-optimum(l))/b**6/(15-t)<F(1321,10**10)
    A,B=F(144,1000),F(189,1000)
    margin=720*A**6*(1/B**2-5*((1/A-1/B)/2)**2)-(30*d*B**4+6*q*80*B**4)
    assert margin>F(13421,100000) and 6*B**6<b**6 and min(18*A/B,6*(1-B)/B)>t
    assert min((F(1,6)-A)**2,(B-F(1,6))**2)>F(5,6)*F(55,100000)
    print('PASS pentagon densities, value, proportions, contraction and strict concavity',flush=True)
if __name__=='__main__':verify()
