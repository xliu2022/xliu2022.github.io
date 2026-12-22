"""Uniform tail lemma, reusing the nine-point moment in the dependency."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError
m,M,L,g,p,s=map(Q,('.991','1.719','.716','.004365','.035','.57'))
a,k,f=map(Q,('.209','.75','.93'))
assert Q('1.692')/M**2>s and m*m/M>s and Q('1.692')**2>k*k*M**3
assert a*a*M<(m-L)**2 and a*k-a*a*(1+3*L**2/(32*m*m))/f>Q(4,27)*L
assert (1+p/m)*k*k/6<Q('.10')
def root(x):return Q(isqrt(int(x*10**18)),10**9)
def top(x):return -(-x.numerator//x.denominator)
def ceil(x):return Q(top(10000*x),10000)
def kk(x):return 1/(root(m)+root(m-x))**2
j=f*Q('.1')*p**3/(1-f)
for loop in range(8):
    e=Q(next(i for i in range(1,2000) if s*Q(i,10000)**3>24*j),10000)
    z=Q(next(i for i in range(1,4000) if Q(i,10000)-Q(i,10000)**2*kk(Q(i,10000))/s>e+2*p),10000)
    # h - h² k(h)/s is concave
    assert L-L**2*kk(L)/s>e+2*p
    w=2*z*kk(z)/s
    H=ceil((e+2*p)/(1-w))
    assert H<Q('.3')
    share=ceil(24*g*H/(s*(1-w)**3))
    assert share<1
    print('widths / 10000', *(int(x*10000)for x in (e,z,H,share)))
    j=g*(H**4+p**4)/(1-share)
assert H<Q('.12') and w<Q('.112') and share<Q('.034')
assert kk(Q('.12'))<Q('.27') and kk(Q('.038'))<Q('.26')
assert Q('.96')*s*Q('.776')**3/24>8*g*Q('.12')
def boot(A,B,P,k0,cut):
    for n in range(int(cut*10000),8596):
        u=Q(n,10000);v=Q(n+1,10000)
        H=P/(1-min(v/A,Q(1,2)))
        assert Q('.96')*(u-B*k0*H)**3>24*g*B*H*v
boot(Q('1.6'),Q('1.08'),p,Q('.54'),Q('.098'))
boot(m,M,Q('.004'),Q('.54'),Q('.034'))
assert Q('.098')/Q('1.6')<Q('.062') and p/Q('.938')<Q('.038')
assert Q('.034')/m<Q('.035') and Q('.004')/Q('.965')<Q('.005')
def K(t):return (Q(1,16)+3*t/8+13*t*t/16)/Q('.953')
def N(t):return K(t)+Q('.52')*t*t
assert N(Q('.124'))<Q('.15')
boot(Q('1.6'),Q('1.08'),p,Q('.15'),Q('.076'))
assert Q('.076')/Q('1.6')<Q('.05')
def W(t):
    x=t/10
    return (1-t)/(1-3*x/2+x*x-x**3/2)
prev=mx=total=0
for i in range(1000):
    y=Q(i,1000);t=Q(i+1,10000)
    total+=W(y)*(N(t)-prev)
    mx=max(mx,W(y)*K(t))
    prev=N(t)
assert max(mx,total)*Q('.076')<2*Q('.00436')
assert Q('.076')*Q('.038')/m<Q('.003') and Q('.034')*Q('.005')/m<Q('.0002')
assert Q('.034')/(Q('.965')*m)<Q('.036')
assert Q('.038')+Q('.003')/Q('.964')<Q('.042')
assert (Q('1.6')-Q('.042'))**2>Q('1.714') and (Q('1.009')+Q('.042'))**2<Q('1.692')
assert Q('1.009')-Q('1.025')*Q('.286')<L
assert Q('2.011')-Q('1.025')*Q('.286')<M
assert (Q('1.673')-Q('.055'))*m>Q('1.6')
assert Q('.055')*Q('1.009')/(Q('1.673')-Q('.055'))<p
assert Q('1.009')+2*p<Q('1.08')
print('Vertical and later projections PASS')
