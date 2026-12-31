"""Exact, outward-rounded one-dimensional subdivision for the weighted star condition."""
from fractions import Fraction as Q
from math import isqrt
D=10**10
def up(x):
    return Q(-((-x)//Q(1,D)),D)
def sqrt_up(x):
    return Q(1+isqrt((D**2*x.numerator)//x.denominator),D) if x else Q(0)
def interval(s0,s1,delta,nu,h):
    # s0, s1 bound sqrt of the variance of the classified masses (not normalized).
    u=Q(1,6)
    g=delta-nu*s0**2
    if g<=0:return None
    b=g/h
    rho=up(s1/(1-b)); r=6*rho
    assert r<=Q(3,20)
    a=(Q(7,6)-Q(8,3)*r-5*r*r)/54
    assert a>0 and h>=Q(1,8)
    P=up(12*g/((1-b)**4*a))
    assert P<Q(1,5)
    Z=up((1-sqrt_up(1-4*P)+Q(1,D))/2)+Q(1,D)
    assert 0<Z<Q(1,2) and Z-Z**2>P
    d=up((u+rho)*Z)
    ell=(1-b)*u-s1
    m=2*ell-d
    assert m>0 and ell>d
    moves=up(g/m)
    assert 4*(ell-d)>3*moves and 2*d+2*moves+b<h
    # b + moved <= g/min(h,m) by linearity.
    R=up(s1+g/min(h,2*m/3))
    X=up(d+g/min(h,m))
    assert R<=Q(1,40)
    B=Q(1,21)-Q(77,100)*R-20*R**2
    C=Q(1,2)+R+18*R**2
    def loss(x):
        E=min(g,x*x)
        return 6*g+3*C*(x/2+E/x)+x*x+6*E
    top=sqrt_up(g)
    U=6*g+3*C*(top/2+top)+top*top+6*g if X>top-Q(1,D) else loss(X)
    U=max(U,loss(X))
    return B-U,X,P,R
def verify(delta=Q(1,4000),nu=Q(3,5),h=Q(149,1000),n=10000):
    # Check the estimates used to absorb the three constant words.
    L=Q(24,259)
    q=Q(116,1000)
    assert q<Q(1,4) and Q(8,9)*q*(1-q)**3+2*q*q*(1-q)**2<L and 6*q*q<L
    t0=Q(1,4000)
    b=Q(1,8);z=t0*20/3;t=t0*20/27
    assert 4*z+4*b**3+12*t+Q(3,40)<L
    b=z+4*t/Q(3,40)
    assert b<Q(12,1000)
    b=z+t/Q(104,1000)
    assert b<Q(4,1000) and Q(1,500)+Q(27,20)*(q-b)>=Q(3,20)
    step=Q(1,n)
    vals=[]
    for i in range(n):
        z=interval(i*step,(i+1)*step,delta,nu,h)
        if z is None:break
        vals.append(z)
    assert (len(vals)*step)**2*nu>=delta
    S,X,P,R=zip(*vals)
    print('slices',len(vals),'slack minimum',float(min(S)),'at',S.index(min(S)),'D',float(max(X)),'P',float(max(P)),'radius',float(max(R)))
    assert min(S)>Q(14,10000) and max(P)<Q(144,1000)
    assert max(X)<Q(32,1000) and max(R)<Q(21,1000)
if __name__=='__main__':verify()
