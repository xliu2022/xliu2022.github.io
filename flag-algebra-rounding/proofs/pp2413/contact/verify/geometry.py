"""Rational checks for the two contact regions and central intervals."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("assertions required")
def qs(*ss):
    return map(F,ss)
p,P,B,C,g,G=qs('.289','.305','1.673','1.731','.004363','.004365')
r,R=qs('.030','.034')
for z,low in [(F('1.1058'),True),(F('1.1114'),False)]:
    h,j,d=(p,g,B) if low else (P,G,C)
    expr=4*j*z**3*h*(d-h*(z-1))-(z-1)**2
    assert expr>0 if low else expr<0
h,H,t,T=qs('.319','.34','.017','.0206')
ratio=F('1.013')
assert F('1.006')/F('.994')<ratio and 1/ratio>F('.987')
assert p+r>=h and P+R<=H
assert 4*g*h**3>t*t*(C-r) and 4*G*H**3<T*T*(B-R)
assert ratio*T<F('.021')
assert (P+R)*(C-r)<4*g*F('5.76')**2
assert C**2*4*G*H<F('.105')**2*(B-R)
assert F('1.625')*P<F('.496') and F('1.625')/F('1.1058')<F('1.48')
assert (1-F('.055')/p)/F('1.1114')>F('.72')
assert P*F('1.1114')-F('1.099')*P<F('.004')
assert 1/C>F('.577')
assert B/(ratio+F('.021')+F('.12'))**2>F('1.24')
assert (B+p-F('.55'))*F('.28')-(F('.55')-p)>F('.13')
assert F('.13')*F('.04')*F('.12')>F('.0000275')
assert F('.987')-ratio*F('.496')>F('.40')
assert F('.28')*(B+p-F('.55'))>F('.55')-p
assert F('.496')<F('.51') and F('.55')<F('.987')-F('.021')
a=2*G*F('5.76')
assert a*6<F('.302')
assert a*(F('1.48')**2+2*F('1.48')+3)<F('.410')
assert a*F('.28')**2<F('.005')
assert sum(qs('.302','.36202','.005','.146','.002'))<F('.82')
assert sum(qs('.410','.37','.05','.05'))<=F('.88')
assert F('.88')+F('.035')<=F('.915')
assert F('1.6e-9')*(1+ratio**4)<F('.085')*F('5e-8')
print('Geometric constants and two-end budget PASS')
# Each union of short pairs is charged in the horizontal slices x>=H.
# Here use the coarser area estimate (U-x) f'(H)^2 in the initial region.
assert B+p-F('.496')>F('1.46')
for z,a in [(F('.08'),F('.45')),(F('.08'),F('.5')),(F('.52'),F(48,52))]:
    w=z*H
    assert 12*G*w<F('.05')*F('1.46')*F('.577')**2*(a-F('.56')*w/F('.577'))**3
w=F('.08')*H
assert F('1.12')*w*w/t<F('.05')
assert 2*G*w*w<F('.002')*t*F('.95')*F('.55')**2
print('Short pairs by squared vertical distances PASS')
# Rounding-free interval check on W (units 10^-6).
# W^4 coefficient 4365/1e6, cost .035*.987*s^2/12, s=d/1000.
Q=10**6
def bound(L,d,allow): # allowance in units 10^-13
    # For L=0 use monotonicity after division by W^3
    if not L:
        w=F('.12')
        s=F(d,1000)
        assert G*w<F('.035')*F('.987')*s*s/12*(1-F('.54')*w/s)**3
        return
    # max(w-L-.54*w^2/s,0) >= num/den.
    den=Q*Q*d
    scale=12*Q**2*den**3
    for v in range(0,120000+L):
        u=v+1
        num=max(0,(v-L)*Q*d-540*u*u)
        assert 4365*u**4*scale*10**13 <= (35*987*d*d*num**3*10**13+allow*scale)*Q**5
for row in [(0,577,0),(4000,577,30),(21000,1240,15600)]:
    bound(*row)
assert 15630<16000
print('Central intervals and both flat ends PASS')
