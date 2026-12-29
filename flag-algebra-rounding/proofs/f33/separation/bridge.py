"""All decimals in the bridge are interpreted as fractions."""
from fractions import Fraction as F
if not __debug__: raise SystemExit('Assertions required')
E,m,n,a,A,t,c=map(F,['.00086','.153','.223','.22825','.24575','.37530','.18765'])
r=F('.009')
l=c-F('.0175')
assert l**2-(2*l-F('.1834'))**2/2>F('.0165')
k=1-E/F('.0165')
R=1-2*E/m**2
R0=R-E/(m*a)
assert k>F('.9478') and R>F('.926') and R0>F('.9')
assert (k-2*r/m/R0)*F('.0028')>F('.0022')
assert (k-2*F('.0053')/m/R0)*F('.0028')>F('.0022')
def hc(h,g):
 return F('.000825')*n/(F('.18')*k*(1-2*h/m-2*r/m-E/m**2-(g+E/m)/a))
def mc(h):
 return F('.00261')*F('.26325')/(F('.24')*k*(1-2*h/m/R))
H,G=F('.0028'),F('.0064')
assert mc(H)<F('.0033')
assert hc(H,G)<F('.00145')
assert hc(F('.00145'),F('.0033'))<F('.0014')
H,G=F('.0014'),F('.0033')
print("PASS H-H plus H-M < .0028, H-M < .0014, M-H < .0033")
assert 2*E<F('.042')**2
assert F('.00130')/F('.3')<F('.0048')<F('.0165')
assert F('.0039')<F('.0048')
assert 2*F('.0048')<F('.098')**2
assert 4*G<F('.014')
assert F('.77')-A-c-F('.098')>F('.238')
assert t-F('.098')-F('.014')-H>F('.238')
assert 2*F('.238')-F('.014')>F('.46')
d=F('.0039')
assert A+d/F('.46')+F('.46')/84<F('.26')
assert t-d/F('.46')-F('.46')/82>F('.36')
assert d*(1/F(21)+1/F('20.5'))<(A+t-F('.60'))**2
assert F('.26')**2*F('.00885')<F('.0006')
p=F('.554');K=2/(p**2*(1-F('.25')**2));nu=11
P=p+1/(4*nu*p);X=F('.16816');assert (A-F('.232'))**2>d/21; a=F('.232');lo=a-F('.002')/F('.46')
assert (A-lo)**2<F('.002')
assert lo>F('.223') and nu*(p-F('.057')/lo)**2>1
assert lo>F('.227') and P*lo>F('.134')
for i in range(2270,2600):
 L=F(i,10000);U=F(i+1,10000)
 err=max(0,L-A,A-U)
 assert P*L>F('.134')
 assert F('.23')-(1/P-1)*X+(nu*(F('.002')-err**2)/(K*L)+(1-P)**2*K*U**2/(4*nu))/P<F('.14')
q=F('.26')/(k*(1-2*H/m/R))
assert q*F('.008')<F('.00225') and q*F('.00898')<F('.00252')
assert F('.14')+F('.00225')/F('.134')<F('.157')
print('PASS masses, weighted low side and I, uv; coefficient',float(q))
assert q*F('.000185')/F('.15')<F('.000346')
assert F('.415')-F('.26')>F('.151') and F('.45')-a+G<F('.231')
# h5 transfer, charging losses only to misclassified rows
# Each side contains M only from one original side.
assert F('.77')-F('.26')-n>=F('.287')
assert F('.36')-4*r-H>=F('.287')
assert 2*F('.287')-F('.014')>=F('.56')
R1=4/(p*F('1.25'))
assert F('.26')*F('.0013')/R1<F('.000059')
assert a-F('.0013')/F('.46')>F('.229')
J=F('.000059')
assert (F('.14')**2+2*J/F('.134'))<F('.56')*F('.229')/R1
assert 2*F('.0013')/(F('.46')*F('.134'))<1
print("PASS triangle on H < .000346 and integral uv < .000059")
