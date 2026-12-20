"""Rational estimates for C7, C8 and C9 and the shared replacement checks."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Checks require assertions")

def exp_enclosure(x):
    x=F(x)
    if x<0:
        lo,hi=exp_enclosure(-x)
        return 1/hi,1/lo
    assert 0<=x<=4
    lo=sum(x**i/fac(i) for i in range(33))
    return lo,lo+x**33/fac(33)/(1-x/34)

def hi(x):
    return exp_enclosure(x)[1]

def lo(x):
    return exp_enclosure(x)[0]

def incidence():
    # All possible words, arbitrary external point. Theorem uses k>=7.
    for k in range(7,11):
        allbits=(1<<k)-1
        req=[(1<<((i-1)%k)) | (1<<((i+1)%k)) for i in range(k)]
        ban=[allbits ^ r ^ (1<<i) for i,r in enumerate(req)]
        def roles(x):
            return [j for j in range(k) if x&req[j]==req[j] and x&ban[j]==0]
        for x in range(1<<k):
            a=roles(x)
            assert len(a)<=1
            if not a:
                assert sum(bool(roles(x^(1<<i))) for i in range(k))<=2
                continue
            j=a[0]
            for i in range(k):
                if i!=j:
                    assert req[i]&~x and ban[i]&x
                    assert not roles(x^(1<<i))
        # Every proper repeated class needs two changes at its cut.
        for x in range(1,allbits):
            n=x.bit_count()
            if n<2:continue
            incident=0
            for j in range(k):
                if x>>j&1: continue
                t=(req[j]&x).bit_count()
                incident+=min(t,n-t)
            assert incident>=2
        # Correcting a defect triangle must create a shorter prime cycle
        # across its three distinct labels, or a transversal triangle.
        if k>=8:
            for ijh in combinations(range(k),3):
                gaps=[(ijh[(r+1)%3]-ijh[r])%k for r in range(3)]
                n=gaps.count(1)
                if n==1:
                    lengths=[1+g for g in gaps if g>1]
                    assert sum(lengths)==k+1 and 5<=max(lengths)<k
                else:
                    assert n in (0,2) and k-1>=5
        print(k,'all',1<<k,'words, all proper cuts, and applicable triangle gaps passed')

def seven_and_eight():
    # Upper bound for a class mass.
    z=F('.03')
    e=F('.0069')
    cap=F('1.14')
    mult=F('1.031')
    def upper(A):
        return A*hi(1-A)+mult*(z*z/2+F('.006')*max(A,F('1.15'))+(A/7)**6)
    assert hi(z)<mult and F(25,4)*hi(-2)<1
    # on [1.14,2] the derivative of (A-1)e^(1-A) is nonnegative
    assert (cap-1)*lo(1-cap)>mult*(F('.006')+6*F(2)**5/7**6)
    for A,b in [(cap,'.999'),(F(2),'.75'),(F(5),'.27')]:
        assert upper(A)<F(b)
    assert cap<=5*F('.23') and F('.23')*z==e==F('.006')*F('1.15')
    # Removal of exterior vertices.
    assert 1-z-(cap/7)**6>F('.969')
    assert e/F('.969')**2<F('.0074')
    assert 7*(cap/6)**6<F('.00034')
    assert 2<F('.23')*lo(3)
    assert 1-F('.969')*(1-F('.00034')-hi(3)*e)<F('.167')
    assert 1-F('1.5')*F('.167')==F('.7495')>hi('-.29')
    assert lo('-.29')>F('.29')/2
    assert hi('-.2')+F('.2')**2/4<F('.829')<1-F('.167')
    assert cap*F('.2')<F('.23') and cap+z<2
    # Net gain from correcting defective pairs.
    amin=F('.993')
    B=F('.0071')
    delta=F('.232')
    assert 1-e-(cap/7)**6>amin and e/amin**2<B
    assert F('.23')/amin<delta
    assert cap**6/(4*4**4)<F('.0022')
    star=(1/(4*amin)+F('.0022')/amin)*2*delta*cap
    assert star<F('.136')
    gain=amin*(1-delta-B/2-F('.136'))/cap**2
    assert gain>F('.47')
    assert hi(4)*e/2<F('.2')
    # Bound sqrt(2D) by 0.1175 to avoid floating-point square roots.
    assert 2*e < F('.1175')**2
    price=F(7,4)**4*2*F('.1175')/6+F(7,3)**3*e/2
    assert price<F('.42')
    assert gain-price>F('.05')
    print('certified core gain per D exceeds',gain,'and remaining price below',price)


def test(cond):
    if not cond:
        raise ArithmeticError("comparison failed")

def nine():
    z=F('.05355')
    A=F('1.23')
    bound=F('.016065')
    T=F('.0105')
    test((1+F('4.1'))*T==z and F('.3')*z==bound)
    test(z/F('4.1') < F('.01307'))
    test(z*z/2 < F('.001434') and exp_enclosure(z)[1] < F('1.056'))
    rhs=lambda x:x*exp_enclosure(1-x)[1]+F('1.056')*(F('.001434')+F('.01307')*x+(x/9)**8)
    for x,up in ((A,'.996'),(F(2),'.765'),(F(5),'.172')):
        test(rhs(x)<F(up))
    test((A-1)*exp_enclosure(-1)[0] > F('1.056')*(F('.01307')+8*F(2,9)**7/9))
    test((A/9)**8 < F('.000001') and 9*(A/8)**8 < F('.000003'))
    E=F(9,6)**6
    test(E<F('11.391') and 2<F('.3')*E)
    test(exp_enclosure(-F('.016066'))[0]*(1-F('.000003')-F('11.391')*bound)>F('.803'))
    test(1-F('1.5')*F('.197')>exp_enclosure(-F('.36'))[1])
    test(exp_enclosure(-F('.36'))[0] > F('.36')/2)
    test(exp_enclosure(-F('.24'))[1]+F('.24')**2/4<F('.802'))
    test(A*F('.24')<F('.3') and A+z<2)
    L=F('.983')
    B=F('.017')
    D=F('.306')
    test(1-bound-(A/9)**8>L and bound/L**2<B and F('.3')/L<D)
    test(A**8/(4*6**6)<F('.00003'))
    test((1/(4*L)+F('.00003')/L)*2*D*A<F('.193'))
    test(L*(1-D-B/2-F('.193'))/A**2>F('.31'))
    test(F(9,5)**5*bound/2<F('.152'))
    print("C9 scalar checks passed.")


if __name__ == "__main__":
    incidence()
    seven_and_eight()
    nine()
    for k in range(7,11):
        assert F(4*k*(k-1), k**k-k) < F(4,5)**(k-2)
    print("Repair and balancing estimates passed.")
