"""Exact arithmetic for the tail lemma. Python standard library only."""
from itertools import permutations
from fractions import Fraction as F
if not __debug__: raise RuntimeError("assertions are required")
def grid(n):return (F(i,n) for i in range(n+1))
def moment():
    # All 9-point orders. c counts 2413. s counts inversions with a marked intermediate ordinate.
    best,seen=0,0
    for p in permutations(range(9)):
        c=s=0
        for j,y in enumerate(p):
            for k in range(j+1,9):
                x=p[k]
                if x>=y:continue
                s+=y-x-1
                for a in p[:j]:
                    if x<a<y:
                        for e in p[k+1:]:c+=a<e<y
        assert 27*c<=24*s
        if s and 27*c==24*s:best+=1
        seen+=1
    assert seen==362880 and best
    print("9-point moment PASS",seen,"equality with positive moment",best)
m=F('.996'); M=F('1.681'); L=F('.677')
p=F('.021'); a=F('.245'); k=F('.76')
g=F('7/1600'); low=F('.00436'); d=F('1.69')
assert F('.104739955')/24>low and F('.104769')/24<g
assert d/M**2>F('.58') and m*m/M>F('.58') and d**2/M**3>k*k
assert a*a*M<(m-L)**2
assert a*k-a*a*(1+3*L**2/(32*m*m))/F('.8')>F(4,27)*L
# Cost of extending the reference. Within p of an endpoint u ratios are < 1+p/m.
assert (1+p/m)*k*k/6 < F('.10')
# 2J <= 2*.8J + 2*.8*.10 p^3 gives J<=.40 p^3.
assert F('.4')*p**3 < F('.58')*F('.06')**3/24
def kk(H,c):
    # (sqrt(m)+sqrt(m-H))^{-2} < c
    return (1/c-2*m+H)**2 < 4*m*(m-H) or 1/c<2*m-H
assert kk(L,F('.42')) and kk(F('.12'),F('.27')) and kk(F('.024'),F('.26'))
for h in [F('.12'),L]:
    assert h-2*p-F('.42')*h*h/F('.58')>F('.06')
assert F('.12')*(1-F('.54')*F('.12')/F('.58'))-2*p>F('.06')
assert F('.54')*F('.12')/F('.58')<F('.112')
assert F('.58')*F('.888')**3/24*F('.034')>g*F('.12')
# Two surviving arms: need at most .068 J on wholly active intervals.
share=F('.96')
assert 2*share+2*F('.034')<2
# H<=2r
assert share*F('.58')*(1-2*F('.112'))**3/24>g*8*F('.12')
print('energy, short components and active charges PASS')
def K(t):return (F(1,16)+3*t/8+13*t*t/16)/F('.972')
def bound(t):return K(t)+F('.52')*t*t
def bootstrap(k0,cap):
    # Az = u. 0<z<1/2, H<=p/(1-z). Necessarily
    # .96 (u-1.681*k0*H)_+^3 <= 24*g*1.681*H*u
    for j in range(int(cap*10000),8406):
        u=F(j,10000);v=u+F(1,10000)
        H=p/(1-min(v/m,F(1,2)))
        assert share*(u-M*k0*H)**3>24*g*M*H*v,(j,k0,H)
    print("Az <",cap,"with range coefficient",k0)
bootstrap(F('.54'),F('.096'))
assert F('.096')/m < F('.1') and p/F('.9')<F('.024')
assert bound(F('.20'))<F('.197')
bootstrap(F('.197'),F('.076'))
assert F('.076')/m<F('.077')
# comparison at rank h-2*r*v. Use H<=h, 2r/h <= 2z < .154.
# Integral of W wrt inward suffix masses. Upper step sums use left endpoints.
z=F('.077')
def W(v):
    x=2*z*v
    return (1-v)/(1-F(3,2)*x+x*x-x**3/2)
assert 3*z < 1-3*z
prev=total=mx=F(0)
for i in range(1000):
    v=F(i,1000);w=F(i+1,1000)
    t=2*z*w
    total+=W(v)*(bound(t)-prev)
    prev=bound(t)
    mx=max(mx,W(v)*K(t))
assert F('.076')*max(total,mx)<2*low
print('projection PASS',float(total),float(mx),'cutoffs',float(2*low/F('.076')))
assert F('.076')*F('.024')/m<F('.002') and F('.024')*F('.077')<F('.002')
assert (F('.327')-F('.318'))>0
assert (F('1.65')-F('.04'))**2 > F('1.715')
assert (F('1.01')+F('.04'))**2 < F('1.69')
moment()
