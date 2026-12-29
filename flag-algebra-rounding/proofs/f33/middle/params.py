from fractions import Fraction as Q
if not __debug__: raise RuntimeError
def qs(x):return list(map(Q,x.split()))
A,T,C,K,r,D=qs('.24575 .37530 .18765 3.465 .06 .0036')
assert K*K>12 and r*r==D and Q('1.733')**2>3
assert min(A+T-Q('.45'),A+C-Q('.25'),Q('.77')-A-C)>Q('.165')
assert Q('1.48')-(K-Q('1.48'))*Q('1.733')<0
for R in [0,r]:
 X=(D-R*R)/(Q('.171')-Q('1.733')*R)
 for a in [A-R,A+R]:
  assert Q('.185')<=a<Q('.415') and a>X
  for u in [0,Q('.185'),a]:
   for v in [0,Q('.23'),Q('.415')-u]:
    assert 2*max(0,Q('.415')-u-v)+8*u*v+8*(a-X)*max(0,v-Q('.23'))>=Q('.33')-K*R
b=Q('.025')
assert Q('.33')*b-2*D>(K*b)**2/8
assert 8*(A+r)<Q('2.47') and Q('2.47')+K*K/4<Q('5.48')
for d,hi,lo,k in [qs('.0036 .025 .0145 4'),qs('.0025 .0145 .009 3.6')]:
 for h in (hi,lo):assert h*(Q('.33')-Q('5.48')*h)>d
 assert k*(Q('.33')-Q('5.48')*lo)>1
delta=Q('.00086')
for g,k,cap in map(qs,['.0022 3.6 .00530','.00535 3.6 .00845','.0132 5 .01750']):
 assert g/k+delta<(Q('.0025') if k<4 else D) and g+k*delta<=cap
assert Q('.00530')<Q('.024')*Q('.22825')
a,k=qs('.26325 4.2')
for g,cap in map(qs,['.008 .00306','.00898 .00332']):
 h=g+k*delta
 assert h/k<D and h<Q('.013') and 4*(a+h)<k*a and a*h<cap
assert Q('.00306')+Q('.00332')<Q('.0065')
print('PASS transfer H M L La Lb')
t0,t1,db,eta,s0,s1=qs('.35689 .39371 .04421 .001067 .1433 .2302')
assert Q('.415')-a-Q('.00845')>=s0 and Q('.45')-Q('.22825')+Q('.00845')<=s1
c0=(t0-db)/2;cd0=(t0**2-db**2)/4
assert 6*cd0**2>Q('.00588') and max(1/c0**2,2/cd0)*eta<Q('.069')
for v in [s0/t1,s1/t0]:
 assert (v**4+(1-v)**4)/(1-(db/t0)**2)**2 < Q('.205')
for B,goal,Qnext in map(qs,['.205 .00447 .033','.033 .00270 .015','.015 .00259 .014']):
 O=Q('.0074')*Q('.00185')/(Q('.00588')*(1-Q('.069')-2*B))
 assert O<goal
 m=(goal+eta)/2
 q=m/c0;p=s0-q;j=m/p
 assert (q**2+j**2)/c0**2<Qnext
 print('Mp odd <',goal)
assert p>0 and min(c0,p)*Q('.014')>m
moved=eta/(t0-Q('.014'))
assert moved<Q('.00312') and t0>2*Q('.014')+2*moved
assert c0-moved>Q('.153') and db+2*moved<Q('.0505')
assert moved+Q('.014')<Q('.0172')
print('PASS simultaneous two-colouring')
# assign each middle row by its closer ideal side on the s6 partition
r0=Q('.0172');b=Q('.00271');h=Q('.153');a=Q('.22825')
assert 2*Q('.02933')**2>2*delta
# good pairs preserved, changed M rows charged twice, mislabelled H,L also charged
assert Q('.332')-K*Q('.02933')-Q('2.208')*b>2*(r0+Q('.0175'))+2*Q('.02933')*Q('1.733')+3*b
assert 2*(t0-2*Q('.014')-moved-b)>2*r0+2*Q('.02933')*Q('1.415')+5*b+2*moved
# direct weighted transfer
n=Q('.0344')
assert 2*r0<=n and Q('.01750')<n
assert (C-n)**2-(2*(C-n)-Q('.1834'))**2/2>Q('.013')
good=1-2*delta/h**2-delta/(h*a)
loss=delta/Q('.013')+(1+(Q('.01750')+2*r0)/a)*max(2*Q('.00530')/h,Q('1.5')*(Q('.01750')/h)**2)/good
assert (1-loss)*Q('.00640')>Q('.00535')
print('PASS M improved row and joint s6 budget')
# h4 visibility and row variance
h4=Q('.002')
assert Q('.04473')**2>h4 and Q('.064')**2>2*h4 and Q('.078')**2>3*h4
assert A+T-Q('.078')-Q('.45')>=Q('.093')
assert A+C-Q('.064')-Q('.25')>=Q('.119')
assert Q('.77')-A-C-Q('.064')>=Q('.27')
assert T-Q('.064')>Q('.311') and A+Q('.04473')<Q('.291')
assert h4/Q('.093')<Q('.0216')
assert Q('.311')-Q('.0216')-Q('.0053')>Q('.27')
assert h4/Q('.27')<Q('.0075')
assert a-Q('.0075')-Q('.0064')>Q('.214')
assert 2/(Q('.554')**2*(1-Q('.25')**2))*Q('.214')*(Q('.214')/Q('.291')-Q('.554'))**2>Q('.0477')
assert h4/Q('.0477')<Q('.042')
assert s0-Q('.0216')-Q('.042')>Q('.079')
assert h4/Q('.079')<Q('.026')
assert h4/(Q('.158')-Q('.026'))<Q('.0152')
assert s0-Q('.0152')>Q('.093')
assert h4/(Q('.186')-Q('.0152'))<Q('.012')
assert h4/(Q('.54')-Q('.012'))<Q('.004')
assert Q('.514')**2>Q('.26325')
assert (Q('.26325')*Q('.04473')+Q('.012')*(Q('.04473')+Q('.514')-Q('.26325')*Q('.174')/(2*Q('.04473'))))**2<Q('.0002')
assert 4/(Q('.554')*Q('1.25'))>Q('5.77')
assert Q('.291')*h4/Q('5.77')<Q('.00015') and Q('.291')*Q('.174')/Q('5.77')>Q('.0065')
print('PASS h4 bounds')
# Final comparisons in the two-root count
m0=Q('.0064')
assert (t1+Q('.0505'))/2<Q('.223') and (t0-Q('.0505'))/2>Q('.153')
assert 1-Q('.26325')-t1==Q('.34304') and 1-a-t0==Q('.41486')
assert Q('.45')-a+3*m0<Q('.275')
assert Q('.41486')/4<a
X=Q('.16816')
assert X*(Q('.41486')-X)<Q('.23')*a
assert Q('.23')>X and 2*(m0+r0)<Q('.45')
assert Q('.00640')<Q('.00845') and Q('.00259')<Q('.0031')
print('PASS same-side pair constants')
