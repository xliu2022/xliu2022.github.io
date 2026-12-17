"""A second test for the record-interval theorem, by scalar rational ranges.
All comparisons are integer, even when the interval includes a cut.
Also checks the numerical constants in the structural proof.
"""
from fractions import Fraction as F
K=F(19883,600000)
C=F(307,1000)
def bern(n):
    return F(n)
def check():
    # First case: b = min(D s /2, 2D h), upper bound on each h,s rectangle.
    def left(l,r,a,b,d):
        if l+a>1:return 0
        D=1-l-a
        # b bounds s, r bounds h; maximum of B*D-B^2/s (B<=2*D*h).
        z=min(b/2,2*r)
        if D*D*z*(1-z/b)+D*r**2/2<K:return 1
        assert d<45
        if (r-l)*2>=b-a:
            c=(l+r)/2
            return left(l,c,a,b,d+1)+left(c,r,a,b,d+1)
        c=(a+b)/2
        return left(l,r,a,c,d+1)+left(l,r,c,b,d+1)
    print('direct small-height boxes',left(F(0),F(26,100),F(0),F(1),0),flush=True)
    # Second case: maximize G_s <= norm(S+G) and H at endpoints and one turning point.
    # (1-x)^2 x/4 is increasing up to 1/3 and decreasing afterwards.
    def f(u):return u*(1-u)**2/4
    def high(l,h,a,b,m,n,d):
        if l+a+m>1:return 0
        b=min(b,1-l-m); n=min(n,1-l-a);h=min(h,1-m-a)
        A=f(max(a+m,min(F(1,3),b+n)))
        if A<K:return 1
        # H(h,s,g)=(1-s-h-g)h^2/2 + s(1-s-h)^2/4.
        # h derivative = h(1-s-g-3h/2)-s(1-s-h)/2
        # s derivative = -h^2/2 + (1-s-h)(1-3s-h)/4
        # Monotonicity bounds avoid a large interval dependency.
        H=lambda q,t:(1-t-q-m)*q*q/2+t*(1-t-q)**2/4
        q=h if l*(1-b-m-3*h/2)>=b*(1-a-l)/2 else None
        t=a if (1-a-l)*max(0,1-3*a-l)<=2*l*l else None
        if q and t is not None:B=H(q,t)
        else:B=(1-a-l-m)*h*h/2+b*(1-a-l)**2/4
        if B<K:return 1
        p=a*max(0,l-n)**2/4
        if p:
            # Minimize over the whole unit interval of mixing weights.
            x=(A-B+p)/(2*p)
            if 0<x<1 and A-p*x*x<K:return 1
        assert d<65
        if h-l>=max(b-a,n-m):
            j=(h+l)/2
            return high(l,j,a,b,m,n,d+1)+high(j,h,a,b,m,n,d+1)
        if b-a>=n-m:
            j=(b+a)/2
            return high(l,h,a,j,m,n,d+1)+high(l,h,j,b,m,n,d+1)
        j=(n+m)/2
        return high(l,h,a,b,m,j,d+1)+high(l,h,a,b,j,n,d+1)
    print('direct joint boxes',high(F(26,100),C,F(0),F(1),F(0),F(1),0),flush=True)
if __name__=='__main__':
    assert F('.215')*F('.785')**2/4<K and F('.468')*F('.532')**2/4<K
    # .070 - 2*.070^(3/2) < K
    assert (F('.070')-K)**2<4*F('.070')**3
    assert F('.198837')/6/F('.07')<F('.474')
    assert F('.00000121151')/F('.057')<F('.00002126')
    assert F('.00000121151')/F('.057')/(24*C)<F('.000002885')
    assert 6*F('.000002885')/F('.215')**3<F('.001742')
    # a <=.20 is impossible. The term aG-G^2/4 is nonnegative for a>=1/8.
    assert K/F('.2')-F('.2')*F('.8')>0
    assert K/F('.125')-F('.125')-F('.5')**2/4>0
    assert 1-F('.307')-F('.20')<F('.5')
    assert F('.6')**2/6<2*F('.2')**2
    # Average of tail cutoffs. Concavity, Cauchy and the exact 231 square deficit.
    c=F('1.9')
    a=F('.27'); d=F('.032')
    assert a**3/(12*c)<K/4*(1-(1-d)**4)
    assert (F('.367')*a*a+F('.434')*a*d)<K/4*sum((1-d)**j for j in range(4))
    assert 3 < (2*F('.367')+1)**2 and 3< (4*F('.434'))**2
    assert F('.198836597027729')-F('.198836596027700')>39*F('2e-11')
    print('PASS constants')
    check();print('PASS joint upper band by rational intervals')
