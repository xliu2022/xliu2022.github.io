from fractions import Fraction as F
if not __debug__:raise RuntimeError
zero=F(0)
a0,c0=F('.24575'),F('.18765')
t0=2*c0
delta,rho=F('.00086'),F('.02933')
assert rho*rho>delta
amin,amax=F('.216'),F('.276')
assert a0-rho>amin and a0+rho<amax
x=F('.00371')
assert 3*delta<(a0+t0-F('.45')-F('.120'))**2
assert delta/F('.120')<F('.0072')
assert F('.24')*x-x*x>delta
assert 3*delta<(F('.20')-(F('.77')-a0-t0))**2
assert F('.23')+x*F('.20')/amin<F('.234')
K=F('3.465')
assert K*K>12 and K>2*F('1.415') and F('1.415')**2>2
q=F('.332')
assert 2*(a0+t0-F('.45'))>q
assert 2*(a0+c0-F('.25'))>q and 2*(F('.77')-a0-c0)>q
p,d=F('.415'),F('.234')
for a in [amin,a0,amax]:
 for u in [zero,p-d,a]:
  for v in [zero,d,p-u]:
   cost=2*max(zero,p-u-v)+8*u*v+8*a*max(zero,v-d)
   assert cost>=q-K*abs(a-a0),(a,u,v,cost)
   assert F('.77')*cost>=a-u,(a,u,v,cost)
   assert F('1.33')*cost>=v,(a,u,v,cost)
   assert F('2.03')*cost>=a-u+v,(a,u,v,cost)
assert 8*amin>1 and 8*amin*F('1.33')>1
assert 2*delta/(q-K*rho)<F('.008')
b=F('.00271')
C=8*amax
B=C+K*K/4
for u in [b,F('.008')]: assert q*u-B*u*u>delta
assert F('.37530')+F('.01841')<F('.394')
assert delta+(F('.394')-q)*b+B*b*b<F('.001067')
assert 2*(F('.77')-a0-c0-F('1.415')*rho)*F('.77')>F('.23')
assert 2*(a0+c0-F('.25')-F('1.415')*rho)*F('1.33')>F('.25')
assert 2*(a0+t0-F('.25')-F('.051'))*F('1.33')>F('.25') and 3*delta<F('.051')**2
assert 1-a0-t0+F('.051')<F('.43')
assert 2*F('.15')*F('.77')>F('.23')
assert 8*(F('.62')-F('.43'))*(F('.62')-amax)>F('.30')
for k,ub in [('.77','.000679'),('1.33','.00117'),('2.03','.001784')]:
 assert F(k)*(delta+C*b*b)+b*b/2<F(ub)
 print('weighted transfer',k,'upper',ub)
print('PASS misclassification < .00271 and ordered edits inside M < .001067')

# s6 combined with m2, all are rational lower and upper comparisons.
lam=F('.16')
delta2=F('.00410')
amin=F('.213')
amax=F('.278')
assert delta2>3*delta
assert delta+delta2*lam<(1+3*lam)*F('.0321')**2
assert a0-F('.0321')>amin and a0+F('.0321')<amax
D=delta+delta2*lam*amax
assert D<F('.001043')
assert D<(1+3*lam*amin)*F('.032')**2
assert a0-F('.032')>amin and a0+F('.032')<amax
assert F('.032')**2*3<F('.056')**2
assert a0+t0-F('.45')-F('.056')>F('.115')
assert D/F('.115')<F('.01')
x=F('.0047')
assert F('.23')*x-x*x>D
assert F('.77')-a0-t0+F('.056')<F('.205')
assert F('.23')+x*F('.205')/amin<F('.235')
assert 1-a0-t0+F('.056')<F('.435')
assert c0+F('.032')<F('.22')
assert F('.77')-amax-F('.22')>F('.27')
assert F('.77')-amax-F('.25')>F('.24')
assert F('.535')+(4*amin-1)*F('.20')>F('.505')
assert D/amin**2<F('.023')
assert 1+100*(F(9,32)-F('.023'))>F('26.7')
assert F('.49')/amin<F('2.31')
assert F('.27')-F('.31')*amax>F('.015')
assert D/F('.24')<F('.00435')
assert (8*amax+F('2.31'))*F('.00435')<F('.03')
for i in range(21300,27800):
 a,b=F(i,100000),F(i+1,100000)
 bound=delta+delta2*lam*b-(1+3*lam*a)*max(0,a-a0,a0-b)**2
 key=min(1+F('26.7')*lam*a,F('.49')/b)
 assert bound<F('.00885')*key*(a-x)**2
print('PASS relative nonedge density inside the actual high set < .00885')


d3=F('.00390')
assert a0+c0+F('.05')<F('.49')
assert d3*(F(1,21)+F(1,82)+F(1,2))<F('.05')**2
assert F('.23')+d3/F('.22')<F('.49')
assert a0+t0-F('.45')>F('.15') and (a0+t0-F('.45')-F('.15'))**2>d3*(F(1,21)+F(2,41))
assert d3/F('.15')==F('.026') and d3/F('.274')+F('.274')/(4*21)<F('.01750')
print('PASS actual high mass and middle window')
lo,hi=F('.22825'),F('.26325')
t,u=t0-F('.01841'),t0+F('.01841')
assert (F('.397')-hi)>F('.335')*u and F('.468')-lo<F('.680')*t
assert t/2>F('.178')
assert F('.397')-hi-F('.0021')/F('.178')>F('.12')
assert F('.0021')+(F('.071')+F('.0021')/F('.12'))**2/2<F('.0065')
print('PASS additional .018 net-degree window')

assert 2*delta<(F('.04421')-F('.00271'))**2
assert F('.001067')+F('.04421')**2/2<F('.00206')
print('PASS middle nonedge excess < .00206')
