"""Reduce the problem to one weighted inequality on the large component."""
from fractions import Fraction as Q
from math import comb
if not __debug__:raise RuntimeError('enable assertions')
h=Q(720,7619);g=Q(197523360,24380792381);L=Q('.0408541203371268')
c=Q('1.069')
def test(a):
    b=1-a
    F=(a**6+b**6)*g+6*h*(a**5*b+a*b**5)
    return L-F+(6*b-c*a)*(h*(a**5+5*a*b**4)+b**5*g-L)
# Degree <=6 polynomial, get monomial coefficients using interpolation.
def bern(f,l,r,n=6):
    samples=[f(l+(r-l)*i/n) for i in range(n+1)]
    coeff=[Q(0)]*(n+1)
    row=[Q(1)]
    for j in range(n+1):
        for i,v in enumerate(row): coeff[i]+=v*samples[0]
        row=[(n*x-j*y)/(j+1) for x,y in zip([Q(0)]+row,row+[Q(0)])]
        samples=[y-x for x,y in zip(samples,samples[1:])]
    return [sum(coeff[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1))for i in range(n+1)]
l=6/(6+c);r=Q('.853')
assert Q('.84463')<l<r
v=bern(test,l,r)
print('Bernstein coeffs', *v)
print('margin floor x 10^12',min(v)*10**12//1)
assert min(v)>Q('1e-7')
print('Weighted component inequality PASS')
