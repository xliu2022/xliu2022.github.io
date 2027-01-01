"""Side masses, high-value support and group sizes. Fractions only."""
from constants import r,sqrtup
def run():
    U,L=r('.06592379095'),r('.06592374733')
    t=r("1.1428636");w=1/(3+t);z=w*t/7;v=6*z
    val=r(45)/8*(6*w**4*(1-2*w)**2+6*t*w**3*v*(1-w-v)**2+42*z**4*(1-w*t)**2)
    assert L<val<r(".065923747333688")
    assert r('.0668124')-U<r('.015')*r('.06')
    # If h(beta)*(F+tD)>=L then (L/4-k)t^2 <= U-L.
    for a,b in [('.015','.00544'),('.00165','.001716'),('.0015','.00171')]:
        assert U-L<(L/4-r(a))*r(b)**2
    assert 2*r('.00086')/(1+r('.00086')**2)>r('.00171')
    assert (U-L)/r('.0009')<r('.00004847')
    assert 9*r('.00171')<r('.02')
    assert 9*r('.00165')<L/4
    f0=L-(U-L)/8
    assert f0>r('.0659237418')>r('.065923739')
    v=r('.0000098')
    assert r('.065923839860414')-f0<r('.01')*v
    def loss(e):
        d=(2*sqrtup(v)+2*e)/r('.24')
        return d*d/8
    e=r('.000269')/r('.064')
    for _ in range(4):
        e=(r('.000019')+r('.001')*loss(e))/r('.064')
    assert e<r('.000299')
    e=r('.000299');q=loss(e);assert q<r('.000103')
    o=(r('.000019')+r('.001')*q)/r('.03')
    assert o<r('.000637');o=r('.000637')
    x=r('.25')-sqrtup(r('.75')*(r('.019')+q))-sqrtup(q/2)
    assert x>r('.12')
    for _ in range(4):
        x=r('.24')-sqrtup(2*v/x)-e/x
    assert x>r('.2294')
    x=r('.2294')
    assert r('.24')+sqrtup(2*v/x)+o/x<r('.2521')
    assert r('.28')-(sqrtup(2*v*(1-x))+o)/x>r('.2602')
    assert r('.28')+(sqrtup(2*v*(1-x))+e)/x<r('.2983')
    print('PASS all ratios, beta < .00086, forbidden < .00004847, e < .000299, o < .000637')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run()
