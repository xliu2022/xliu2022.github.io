from fractions import Fraction as F
if not __debug__:raise RuntimeError('Do not use -O')
def numbers(s):return map(F,s.split())
g=F('.105')/48
assert F(32,3)*F('.104739955')>F('1.117226')
assert 1-4*F('.255')+3*F('.255')**4<0
assert F('.22')>96*g*F('1.02')
assert F('.482')<F('.986')**2/F('2.017') and F('.482')>96*g*F('1.031')
for item in ['1.8 1.60','1.5 1.70','1 1.90','.75 2.2','.5 2.8','.4 3.4','.3 4.8','.2 8.5']:
    f,t=numbers(item)
    # r<=p; gain per gamma*p^4
    assert max((1+F(i+1,1000))**4-F(i,1000)**3*f/(12*g)for i in range(1000))<t
print('PASS Jensen bounds and module cap')
# upper error on J, with N/H=1/128
assert F(2*2**44,37*3**37)*F(9,8)<1
assert F(2*2**44,5*2048**5)*F(9,8)<1
assert (39*110+110+20)*16 < 699*128
assert F(2*10**8,19*3**19)*F(9,8)<1
# cut
assert F('.986')**3/F('1.724')>F('.55')>192*g*F('1.014')
assert F('.55')/F('.318')/2>F('.75')
assert 4*g*F('.318')**4*F('1.2')<F('.986')*F('.06')**3
assert F('1.29')**2<F('1.682') and F('1.32')**2>F('1.724')
# projection and estimates after a cut
for row in ['.318 .216 .787 1.741 1.666','.087 .154 .394 2.017 .986',
            '.042 .108 .511 1.741 .986','.016 .069 .511 2.017 .986']:
    b,Y,X,A,H=numbers(row)
    for i in range(1000):
        a,z=F(i,1000),F(i+1,1000)
        h=min(X,F('.511')/(1-z) if z<1 else X,b/a if a>0 else X)
        assert F('.986')*Y*a*a/(2*h*h)+H*Y**2*a/(2*h**3)+F('.986')**2*(1-z)**3/(24*A*h)>16*g
assert F('.986')**2/(24*F('2.017')*F('.511'))>16*g
assert 12*F('2.017')*g/F('.986')**2<F('.38')**3
for row in ['.318 .45 1.014 1.534 .087','.087 .108 2.017 .986 .042','.042 .05 2.017 .986 .016']:
    b,h,a,v,t=numbers(row)
    assert F('.38')**3*h**4<min(h-b,t*v/a)**3
for row in ['.45 .108 .5 1.014 1.534','.108 .05 .5 2.017 .986','.05 .05 .4 2.017 .986']:
    h,r,k,a,v=numbers(row)
    cr=lambda y:next(F(i,1000)for i in range(1001)if F(i,1000)**3>=y)
    assert F('.38')*cr(h)*a/v<k*(1-F('.38')*cr(r))
assert F('1.984')-F('.45')-F('.05')/F('.6')>F('1.38')+F('.069')
assert F('1.014')+F('.108')+F('.05')*F('.4')/F('.6')<F('1.23')-F('.069')
assert 8*g*(F('2.017')*F('1.125')+F('.45')/15)<F('.201')**2
assert F('.201')**2*(F('.318')+F('.047')/F('.986'))**3<F('.047')**2
assert F('.201')**2*F('.45')<(F('.986')*F('.18')/F('1.18'))**2
print('PASS midpoint, marked projection and stationarity')
# lengths and Hessian
d=F('.014')
assert F('1.695')-d-2*d*d>F('1.68') and F('1.712')+d+2*d*d<F('1.728')
assert F('1.984')-F('1.728')/F('.986')>F('.231')
assert F('2.017')-F('1.68')/F('1.014')+F('.047')/F('.986')<F('.41')
assert F('1.18')*F('.047')/(F('.986')*F('.82'))<F('.069')
assert F('1.68')/(2*F('1.775')**2)>F('.26')
assert F('.55')/F('1.633')**2<F('.21')
assert 1/(3*F('1.633')**2)<F('.126')
assert 4*(F('.105')*F('.047')**2/(1-F('.18')**2)+F('.126')*F('.047')**3/(1-F('.18')**3))<F('.002')
assert 18+4*F('.41')<4*(1+F('.231')*F('.986')/F('.047'))
assert F('1.221')**2>F('1.49')
print('PASS basic Hessian constants')
assert (10*d*d)/4<F('.023')**2
assert (F('.023')+d/2)/F('.986')<F('.031')
assert F('1.633')/F('1.014')**2>F('1.7')-F('.113') and F('1.728')/F('.986')**2<F('1.7')+F('.113')
assert (F('1.221')+2*F('.031')+F('.113'))**2<2
assert 8/F('.986')+(4*F('.55')+1)/F('.986')**2<12
assert 36*F('.41')**2*2+4*F('.41')**3*12<16
assert F('1.18')**4/F('.986')**4<F('2.1')
assert F('2.1')*(640*F('.047')**3+48*F('.047')**2)/(1-F('2.25')*F('.18')**2)<1
assert 64*F('1.18')**2*F('.047')/F('.986')**4<5
assert F('.11')>F('.004')+40*g and F('.5')>12*g
print('PASS all curvature constants')
