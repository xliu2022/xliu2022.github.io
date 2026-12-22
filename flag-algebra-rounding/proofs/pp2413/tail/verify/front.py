"""Integer and rational checks for the first step. Endpoints are rounded outwards."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('assertions are required')
N=100000; m=32800; n=32970;B=99900
def down(c):
    if c<n:return 1090
    return max(1600+55*(c-n)//100, 168000*N//(200500-c)-101500)
def cert():
    # All lengths are multiplied by N. A lower bound on the bracket (units N^2).
    near=far=short=N*N
    for c in range(m,m+7000,10):
        t=c+10-m
        for u in range(0,m,10):
            a=u+10
            near=min(near,(B-a-t)*(down(c)-30)-a*(m-u)//4-a*t-t*t//4)
    for c in range(m+7000,100100,10):
        for u in range(0,c+10,10):
            a=u+10;z=max(0,u-n)
            far=min(far,max(B-a,0)*(down(c)-30)+min(B-a,0)*100100+
                    1600*z+275*z*z//1000-a*(c+10-u))
    # Inversions entirely above m, c>=n. Use the pointwise uv <= h^2 / 4,
    # or equivalently (sqrt(B)-sqrt(B-h))^2. k(h) <= .42.
    for c in range(n,100100,10):
        short=min(short,(down(c)-1170)*N-42*(c+10-m)**2//100)
    assert near>15*10**6 and far>18*10**6 and short>40*10**6,(near,far,short)
    print('split bounds (units 1e-10)',near,far,short)
    assert 1170-1090>1 and 2*42*(n-m)**2<100*N
def project():
    # For t in [0, .0666] the coefficient w is decreasing with the height
    # and with t. Normalization check by a rational envelope at t=0.
    r=F('.0333');h=F('.328');lambda0=F('.00436')
    y=F('.0117')
    assert 1-F(3,2)*2*r/h>F(3,2)*2*r/h
    assert (2*F('1.001')*r*y-F('1.66')*y*y)/(4*lambda0*h**3)<F('.90')
    # times in 1/N. Need
    # (2*1.001*r-.999*t) U (h+3t-U)/4 <
    # .00436 (4h^3-6h^2 t+4ht^2-2t^3) (.999-U).
    # For fixed U the determinant is convex in U, use minimum of a quadratic.
    count=0
    for h0 in range(m,n,5):
        h1=h0+5
        for t in range(0,6660,5):
            v=t+5
            # w denominator polynomial decreases in t and increases in h.
            P=4*h0**3-6*h0*h0*v+4*h0*v*v-2*v**3
            a=25*(2*1001*min(3330,h1-29640)-999*t)
            if a<=0:continue
            # 100000 * numerator = 25*(...)*U*(...), denominator 436 P (B-U)
            c=436*P*B
            aa=a*N
            bb=436*P+aa*(h1+3*v)
            if bb>2*aa*h1:assert aa*h1*h1-bb*h1+c>0
            else:assert 4*aa*c>bb*bb,(h0,t)
            count+=1
    assert F('1.001')*r/F('1.66')<F('.021')
    assert F('1.998')-F('.3297')>F('1.66')
    print('first projection PASS',count,'rational quadratics')
project();cert()
