from fractions import Fraction as F
from math import isqrt
def r(q):return F(q)
def sqrtup(x):
    T=10**18
    y=F(isqrt((x.numerator*T*T)//x.denominator)+1,T)
    assert y*y>x
    return y
def run():
    v=r('.00000926')
    assert (r('.065923839860414')-r('.06592374733'))*100<v
    def loss(e):
        d=(2*sqrtup(v)+2*e)/r('.24')
        return d*d/8
    e=r('.000267')/r('.064')
    for _ in range(4):
        e=(r('.000017')+r('.001')*loss(e))/r('.064')
    assert e<r('.000268')
    e=r('.000268');q=loss(e);assert q<r('.000096')
    o=(r('.000017')+r('.001')*q)/r('.03')
    assert o<r('.000571');o=r('.000571')
    x=F(1,4)-sqrtup(F(3,4)*(r('.017')+q))-sqrtup(q/2)
    assert x>r('.12')
    for _ in range(4):
        x=r('.24')-sqrtup(2*v/x)-e/x
    assert x>r('.2298')
    x=r('.2298')
    assert r('.24')+sqrtup(2*v/x)+o/x<r('.2515')
    # Sum of three group equations on the opposite side, using total volume.
    assert r('.28')-(sqrtup(2*v*(1-x))+o)/x>r('.261')
    assert r('.28')+(sqrtup(2*v*(1-x))+e)/x<r('.298')
    # A single orientation is estimated by k(t) = max s(1-t-s)^2.
    # k(.24) - .2288 (t-.24) + (t-.24)^2 dominates k globally.
    # In [0,.25] the second derivative is -8+24t, outside <= 8/9.
    d=r('.24')
    assert d*(1-2*d)**2==r('.064896')
    assert (1-2*d)*(1-6*d)==-r('.2288')
    # d is the average missing degree of the two rows. Center at the common mean mu.
    # E[(d-mu)(d-h)] >= -2 v, by Cauchy and the expansion of h over columns.
    # E[(d-.24)^2] <= 2 v. Use second derivative <= 1.
    assert d-sqrtup(v)>r('.2369') and d+sqrtup(v)<r('.2431')
    # For each interval use left endpoint for affine factor and right for g(1-g).
    def u(g):return (r('.064896')-r('.2288')*(g-d))*(g+r('.0001'))*(1-g-r('.0001'))
    f=max(u(F(i,10000)) for i in range(2369,2432))+(2*r('.2288')+1)*v
    assert f*F(45,16)<r('.03342')
    assert 4*r('.06592374733')-2*r('.03342')>r('.195')
    assert 2*r('.06592384')+2*r('.03342')<r('.201')
    print('one orientation',float(f*F(45,16)))
    print('PASS V<.00000926, cross<.000268, extra<.000571, sizes >.2298, ordinary<.2515, special .261 to .298')
if __name__=='__main__':
 if not __debug__:raise RuntimeError
 run()
