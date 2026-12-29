"""F44 disconnect.  Rational arithmetic throughout."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('keep assertions on')
h=F(720,7619);g=F(197523360,24380792381);L=F('.0408541203371268')
def ceil(x):return -((-x)//1)
def down(x,k=10**9):return F(x*k//1,k)
def up(x,k=10**9):return F(ceil(x*k),k)
def C(t,l):return 5*(F(4,9)*(1/l-t)**3*t*t+F(8,9)/l*t**3)
def trial(l,A,E,ep,xi,T,step=100,verbose=True):
 l,A,E,ep,xi,T=map(F,(l,A,E,ep,xi,T))
 b=1-l
 J=F('2.5')*E*(A**3*F('.22')+b**3*F('2.2'))+10*E**2
 h0=down((L-5*A*b**4*h-b**5*g-J/(1-A))/A**5)
 if h0>h:return True
 def gap(t):return h0-h*(1-t)**5-F('7.5')*E/l**5-C(t,l)
 if min(gap(ep),gap(xi))<=0:
  print('bad gap',float(gap(ep)),float(gap(xi)))
  return False
 assert (h-h0)<(4*h-15*ep**2)/10
 m=up((h-h0)/(4*h-15*ep**2)*A)
 n=up(E/(2*l*xi))
 E1=up(E*b/(l*xi)+2*m*(A*ep+n))
 lo=l-m; hi=A+n; bo=1-lo
 assert lo>F('.8') and hi<F('.852124')
 assert b>=l*xi and F('7.5')*(1+2*b)<=10
 K=5*bo**3*F('.518')/lo**4;M=F('7.5')*E1/lo**4
 tmax=up((ep*A+n)/lo)
 assert tmax<F('.11')
 J1=F('2.5')*E1*(hi**3*(F(4,9)*hi*(1+2*bo/lo)**3+2*tmax)*tmax+bo**3*F('2.2'))+11*E1**2
 h1=down((L-5*hi*bo**4*h-bo**5*g-J1/(1-hi))/hi**5)
 def big(t):return h1-h*(1-t)**5-(K+M)*t-C(t,lo)
 if T<tmax and min(big(T),big(tmax))<=0:
  print('bad mid',float(big(T)),float(big(tmax)),[float(x)for x in [l,A,E,ep,xi,T,tmax,h0,h1]])
  return False
 T=min(T,tmax)
 # Fixed dual parameter for each old degree interval.
 def lower(z,v):
  G=(h0-h*(1-z)**5-F('7.5')*E/l**5)/5
  def dual(i):
   q=F(i,1000)
   d=max(0,1/l-z-q)
   return (G-F(4,9)*d**3*v**2-v**3*min(F(8,9)*(1-z)*d,d*d))/q
  ii=range(40,1120,40)
  opt=max(ii,key=dual)
  r=max(dual(i)for i in range(opt-36,opt+37,6))
  return down((r-4*m/l*min(6*v*ep,3*ep))*(l/(l+n))**4)
 points=[xi]+[F(i,step)for i in range(int(xi*step)+1,step*3//5+1)]+[F('.65'),F('.7'),F('.8'),F('.9'),F(1)]
 rows=[(x,y,lower(x,y))for x,y in zip(points,points[1:])]
 assert all(x<y and r>0 for x,y,r in rows)
 pairs=[(F(3*i,100)*(1-F(i,200)))**2/(6-F(3*i,200))for i in range(101)]
 def net(u,v):
  x,w,r=u;y,z,s=v
  uv=(w+n/l)*(z+n/l)/(1-m/l)**2
  from math import isqrt
  d=F(1+isqrt((10**12*uv)//1),10**6)
  c=min(2*d,2/(3*lo))
  S=((w+z)+2*n/l)/(1-m/l)
  cnt=min(F(4,9),6*d*d)
  if S<1:cnt=min(cnt,max(pairs[ceil(100*S)],F(3,8)*S**3))
  return F('2.5')*(r+s)-10*T*cnt-15*T*c*c*(1/lo-c)-5/lo*(F(8,9)*T**2)-K*(1-l*(x+y)/2+m)-M
 worst,i,j=min((net(u,v),u[0],v[0]) for i,u in enumerate(rows)for v in rows[i:])
 if verbose or worst<=0:print("l,A,E",[float(x)for x in (l,A,E)],"h0,m,n,E1,K,M,h1,tmax,T",[round(float(t),6) for t in [h0,m,n,E1,K,M,h1,tmax,T]],"small",[round(float(x),6)for x in (worst,i,j)],flush=True)
 return worst>0
def curves(a):
 return max(F('.1')*(a-F('.5')),a-F('.81'),F('.5')*(a-F('.77')))*(F('.852')-a)
stairs=list(zip(map(F,['.845','.847','.849','.85','.851','.852']),map(F,['.00028','.00022','.00016','.00010','.00005','.00001'])))
def cap(a):return max(curves(a),max(e for u,e in stairs if a<u))
def basic():
 # Rooted constants, C1 and capped C1 on [.835,1]. 
 a=F('.835'); a0=F('.8')
 for i in range(5000):
  l=F(i,5000);r=l+F(1,5000)
  assert (3*l*(1-l)**2+F(8,9)*l**2*(1-l)+max(0,(3-F(92,9)*l+F(19,3)*l*l)*(r-l))+7*(r-l)**2)<F('.518')
  assert a*(F(4,9)*r*(2/a-1-l)**3+F(8,9)*r**2*(1-l)*(2/a-1-l)) < F('.22')
  assert a0*(F(4,9)*r*(2/a0-1-l)**3+F(8,9)*r**2*(1-l)*(2/a0-1-l)) < F('.28')
 # Initial balance excludes the entire interval [.5,.8405].
 K=lambda a:h*(a**5+5*a*(1-a)**4)+g*(1-a)**5
 for i in range(5000,8405):
  l=F(i,10000);r=l+F(1,10000);b=1-l
  E=max(F('.00028'),max(F('.1')*(r-F('.5')),r-F('.81'),F('.5')*(r-F('.77')))*(F('.852')-l))
  C1=F('.22') if l>=F('.835') else F('.28') if l>=a0 else F('.518')*(1+b)
  C4=F('.518')*(4+b)
  J=F('2.5')*E*(r**3*C1+b**3*C4)+F('7.5')*(1+2*b)*E**2
  assert (1-r)*(L-max(K(l),K(r)))>J,(i,float(E),float(J))
 print('C1, P and early cut exclusions passed.',flush=True)
if __name__=='__main__':
 basic()
 windows=[
 ('.8405','.842','.00041','.025','.085','.0047'),
 ('.842','.843','.00036','.023','.086','.0045'),
 ('.843','.845','.00033','.021','.09','.006'),
 ('.845','.847','.000263','.019','.09','.008'),
 ('.847','.848','.000193','.018','.09','.0082'),
 ('.848','.849','.00016','.017','.095','.009'),
 ('.849','.85','.000119','.015','.097','.0097'),
 ('.85','.851','.000080','.014','.098','.0105'),
 ('.851','.8515','.000041','.012','.10','.0106'),
 ('.8515','.852','.000021','.012','.10','.011')]
 end=F('.8405')
 for w in windows:
  l,A,E,ep,xi,T=map(F,w)
  assert l==end and cap(l)<=E,(l,E,cap(l))
  assert ep<xi<F('.11') and xi>F('.08') and ep<=F('.03')
  end=A
  assert trial(*w,step=150)
 assert end==F('.852')
 print("All three quadratic thresholds and all six steps passed.")
