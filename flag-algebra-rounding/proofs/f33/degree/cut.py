"""Rational checks for mass and root location of the medium-degree class."""
from fractions import Fraction as q
if not __debug__: raise RuntimeError('enable assertions')
a,t,c=q('.24575'),q('.37530'),q('.18765')
A,T=q(21),q('20.5')
d=q('.00390')
def support(gap,z):
    assert gap>0 and d*z<gap**2
support(a+t-q('.45')-q('.15'),1/A+1/T)
assert d/q('.15')<=q('.026')
assert a-(d/q('.274')+q('.274')/(4*A))>q('.22')
r=q('.136')
support(q('.4')-a-r,1/A)
assert q('.4')-q('.23')-d/q('.22')>r
assert q('.15')>r
support(a+c-q('.25')-r,1/A+1/(4*T)+q(1,2))
support(q('.77')-a-c-r,1/A+1/(4*T)+q(1,2))
assert d/r<q('.029')
assert d/(2*r-q('.029'))<q('.017')
h=2*r-q('.017')
assert h==q('.255') and d/h<q('.0153')
assert d/h+h/(4*T)<q('.01841')
print('PASS m3: rectangle, weighted deviations and medium class')
for name,D,k in [('h5',q('.0013'),q('.3')),('m2',q('.00410'),3),('m3',d,1)]:
    assert (c-q('.12'))**2>D/k
    assert (a+c-q('.34'))**2>2*D/k
    assert (q('.53')-a-c)**2>2*D/k
    assert q('.12')-D/q('.09')>q('.074')
    print('PASS',name,'each side has medium mass > .074')
