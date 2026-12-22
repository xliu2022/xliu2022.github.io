"""Exact construction via a symmetric staircase joined by a hyperbola."""
from fractions import Fraction as Q
from pathlib import Path
def logbounds(x,n=75):
    assert 1<x<2
    z=(x-1)/(x+1)
    s=z*z
    p=z
    a=0
    for j in range(n):
        a+=2*p/(2*j+1)
        p*=s
    return a,a+2*p/((2*n+1)*(1-s))
def lower(c,ds):
    D=2-c
    a,b=logbounds(D)
    F=Q(1)-2*(c-Q(1,2))**2+2*D**2*a-3*D**2+4*D-1
    u,v=Q(2),Q(1)
    B=Q(0)
    for i,d in enumerate([*ds,Q(0)]):
        sg=(-1)**i
        assert 0<=d<D/10
        if sg==1:
            U=(D-d)/v
            assert U<=u
            h=u-U;u=U
        else:
            V=(D+d)/u
            assert V>=v
            h=V-v;v=V
        assert u*u>D>v*v
        B+=h**4
        # Cost = int_0^d t^2/(2(D-sg*t)) dt. Use absolute tail bound.
        q=d/D
        cost=D*D/2*(sum(sg**k*q**(k+3)/(k+3) for k in range(40))+q**43/(43*(1-q)))
        F-=8*cost
    assert u*v==D and 0<B<1
    return Q(3,32)*F/(1-B/64)
def profile():
    return list(map(Q,(Path(__file__).resolve().parents[1]/'cert/profile.txt').read_text().splitlines()))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O')
    c,*ds=profile()
    val=lower(c,ds)
    digits=val*10**50//1
    print('p(2413) > 0.'+str(digits))
    assert digits==10473995500820011791724159904931390910812221346661
