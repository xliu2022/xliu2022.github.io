"""Finite rational bounds used in the path proof. No SDP dependency."""
from fractions import Fraction as F
from lower import logbounds
from band import base,lo
if not __debug__: raise RuntimeError('run without -O')
q=F
G=q('.105')/48
assert 8*G==q('.0175') and q(32,3)*lo>q('1.11722')
assert logbounds(q('1.74'))[1]<q('.56')
assert logbounds(q('1.9999'))[1]+q('.0001')<q('.7')
A,B=base(q('.296'))
assert 8*max(A)<q('1.1171') and q('-.001')<8*min(B)<=8*max(B)<0
assert q('1.1171')+q('.001')*q('.796')-q('.6')*q('.296')**2+8*G<q('1.11722')
n=1000
best=0
for i in range(500):
    if 275<=i<324:continue
    # c in [i/n,(i+1)/n], r in [j/n,(j+1)/n].
    A=q('1.1171')+q(max(296-i,0),10**6)-q(3,5)*q(max(i-296,295-i,0),n)**2
    # Multiply the entire bound by 10^12 * 400 * 6*(2000-i)
    k=6*(2000-i)
    den=n**4*400*k
    t=A*den
    assert t.denominator==1
    v=max(min(n,i+j+2)**4*7*k-j**3*n*n*400 for j in range(n-i))
    best=max(best,q(t+v,den))
assert best<q('1.11722')
print('outside interval:',best,'< 1.11722')
assert q('.5')**3/12>2*G
for b,fst in [(q('.36'),True),(q('.11'),False)]:
    # max b(2-b), (2-b)/(1-b)^3 at right endpoint
    assert 48*G*(2-b if fst else 2)*max(16*b,1/(1-b)**3)<1
assert 24*G<q('.375')**3
for H,b,R in [('.52','.36','.157'),('.14','.107','.0275'),('.066','.055','.011')]:
    H,b,R=map(q,(H,b,R))
    assert q('.375')**3*H**4<min(R,H-b)**3
assert q('.157')/q('1.48')<q('.107')
assert q('1.37')**2>q('1.74') and q('1.25')**2<q('1.64')
for hp,h,ratio,fac in [('.52','.14','.5',1/q('1.48')),('.14','.066','.5',2),('.066','.066','.4',2)]:
    hp,h,ratio=map(q,(hp,h,ratio))
    # bound cube roots by rational round-up
    cube=lambda t:next(q(i,1000) for i in range(1001) if q(i,1000)**3>=t)
    assert q('.375')*cube(hp)*fac/(1-q('.375')*cube(h))<ratio
assert 8*G*(2*q('1.125')+q('.52')/15)<q('.2')**2
assert q('.2')**2*q('.416')**3<q('.056')**2
assert q('.2')**2*q('.416')<(q('.18')/q('1.18'))**2
assert q('.2')**2*q('1.18')**3<q('.27')**2
assert q('1.64')/(2*q('1.8')**2)-q('.056')/(2*q('1.58')**2)>q('.2')
assert q('.22')-q('.056')**2/(1-q('.18')**2)/(2*q('1.58')**2)>q('.2')
assert 4*(1+q('.26')/q('.056'))>q(64,3)
assert 64*max(q('.416')**2,q('1.18')**2*q('.056'))<12
assert 2*(80*6*q('.056')**3+4*4*q('.056')**2)/(1-2*q('.18')**2)<1
assert 13*G<q('.2')
print('PASS scalar inequalities')

# Extension to two arbitrary, not necessarily symmetric, monotone paths.
# J <= .3^-1 * 2 * max (G*((c+r)^4-c^4) -.35*r^3/(24*(2-c))).
w=q('.324')
y=q('.35')/(24*q('1.725'))
res=max(2*(G*((w+q(i+1,10000))**4-w**4)-y*q(i,10000)**3)/q('.30') for i in range(7250))
assert res<q('.0006')<q('.085')**3
assert q('1.29')**2<q('1.676') and q('1.32')**2>q('1.725')
assert 2-q('1.32')-q('.085')>q('.59') and 2-q('1.29')+q('.085')<q('.8')
for h,b,r in [('.46','.324','.1339'),('.107','.087','.0195'),('.046','.039','.0065')]:
    h,b,r=map(q,(h,b,r))
    assert q('.375')**3*h**4<min(h-b,r)**3
assert q('.1339')<q('.087')*q('1.54')
assert q('.59')-q('.46')-q('.046')/q('.6')>q('.05')
assert q('.2')-q('.107')-q('.046')*q('.4')/q('.6')>q('.05')
assert 16*G==q('.035')
for row in [('.324','.2','.8','1.725','1.676'),('.087','.13','.41','2','1'),
            ('.039','.093','.525','1.725','1'),('.013','.05','.525','2','1')]:
    b,Y,X,A,H=map(q,row)
    lower_bound=1
    for i in range(1000):
        a=q(i,1000);z=q(i+1,1000)
        h=min(X,q('.525')/(1-z) if z<1 else X,b/a if a>0 else X)
        lower_bound=min(lower_bound,Y*a*a/(2*h*h)+H*Y**2*a/(2*h**3)+(1-z)**3/(24*A*h))
    assert lower_bound>16*G
    print('middle cut:',row,'>',lower_bound.numerator*10**5//lower_bound.denominator,'/10^5')
print('PASS independent paths')

# Section 14. At the symmetric point the upper envelope of the baseline
# Hessian is increasing on the indicated interval.
u=q('1.725')
ll,uu=logbounds(u)
assert 2*q('.676')-uu>0
assert -1-(u*ll-u+1)+(u-1)**2+uu<q('-.14')
assert q('1.675')/(2*q('1.8')**2)>q('.25') and q('.51')/q('1.6')**2<q('.2')
assert q(1,3)/q('1.6')**2<q('.14')
assert 4*sum(a*q('.056')**j/(1-q('.18')**j) for a,j in [(q('.1'),2),(q('.14'),3)])<q('.002')
assert q('1.221')**2>q('1.49') and (q('1.221')+q('.082'))**2<2
assert 18+4*q('.382')<4*(q('.275')/q('.056')+1)
assert 8/q('.999')+(4*q('.51')+1)/q('.999')**2<12
assert 36*q('.382')**2*2+4*q('.382')**3*12<14
assert q('1.18')**4/q('.999')**4<q('2.01')
assert q('2.01')*(640*q('.056')**3+48*q('.056')**2)/(1-q('2.25')*q('.18')**2)<1
assert 64*q('1.18')**2*q('.056')/q('.999')**4<q('5.1')
assert q('.14')>q('.004')+36*G and q('.48')>14*G
print('PASS length variation estimates')
