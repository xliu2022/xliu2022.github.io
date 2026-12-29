"""F44. Conditional disconnection for the short4 window, rational verification."""
from fractions import Fraction as F
from itertools import permutations,combinations
if not __debug__:raise RuntimeError('Assertions required')
h=F(720,7619);g=F(197523360,24380792381)
L=F('.0408541203371268');U=F('.04086')
q0=F('.35')
def down(x,k=10**9):return F(x*k//1,k)
def up(x,k=10**9):return -down(-x,k)
def C(t,l):return 5*(F(4,9)*(1/l-t)**3*t*t+F(8,9)/l*t**3)
def codes():
 E={(0,1),(0,2),(0,3),(1,2),(1,4),(3,4)}
 adj=lambda i,j:int(tuple(sorted((i,j))) in E)
 groups={}
 for i,j,k in permutations(range(5),3):
  if not adj(j,k):continue
  key=adj(i,j),adj(i,k)
  a,b=sorted(4*adj(i,u)+2*adj(j,u)+adj(k,u)for u in set(range(5))-{i,j,k})
  assert 0<a<b
  groups.setdefault(key,set()).add((a,b))
 for edges in groups.values():
  assert not any(set(combinations(S,2))<=edges for S in combinations(range(1,8),4))
 print('Triples verified',groups,flush=True)
def cf():
 for i in range(5000):
  l=F(i,5000);r=l+F(1,5000)
  assert (3*l*(1-l)**2+F(8,9)*l**2*(1-l)+max(0,(3-F(92,9)*l+F(19,3)*l*l)*(r-l))+7*(r-l)**2)<F('.518')
  for a,b in [(F('.835'),F('.22')),(F('.8'),F('.28'))]:
   assert a*(F(4,9)*r*(2/a-1-l)**3+F(8,9)*r**2*(1-l)*(2/a-1-l)) < b
def check(l,u):
 E=up(4*F('.0006')*(max(l,F('.8375'))-F('.818'))*(F('.857')-max(l,F('.8375')))/F('.039')**2)
 b=1-l
 if l<F('.835'):
  K=lambda a:h*(a**5+5*a*(1-a)**4)+g*(1-a)**5
  assert (1-u)*(L-max(K(l),K(u)))>F('2.5')*E*(u**3*F('.28')+b**3*F('2.2'))+11*E**2
  return
 J=F('2.5')*E*(u**3*F('.22')+b**3*F('2.2'))+10*E**2
 h0=down((L-5*u*b**4*h-b**5*g-J/(1-u))/u**5)
 if h0>h:return
 debt=F(80,27)*E/l**5
 def gap(t):return h0-h*(1-t)**5-debt-C(t,l)
 ep,xi=F('.021'),F('.093')
 assert min(gap(ep),gap(xi))>0,(l,float(gap(ep)),float(gap(xi)))
 assert h-h0<(4*h-15*ep**2)/10
 mmax=up((h-h0)/(4*h-15*ep**2)*u)
 n=up(E/(2*l*xi))
 assert b>=l*xi and 1-u>=u*xi
 def lower(z,v):
  G=(h0-h*(1-z)**5-debt)/5
  def dual(q):
   d=max(0,1/l-z-q)
   return (G-F(4,9)*d**3*v**2-v**3*min(F(8,9)*(1-z)*d,d*d))/q
  return down(max(dual(q)for q in qs))
 qs=[F(i,100)for i in range(35,108,3)]
 points=[xi]+[F(i,500)for i in range(47,251)]+[F(i,100)for i in range(51,101)]
 rows=[(x,y,lower(x,y))for x,y in zip(points,points[1:])]
 slopes=list(map(F,['.14','.18','.22']))
 best=1
 for j in range(4):
  m0=j*mmax/4;m=(j+1)*mmax/4
  E1=up(E*b/(l*xi)+2*m*(u*ep+n))
  lo=l-m;hi=u+n-m0;bo=1-lo
  assert lo>F('.8') and hi<F('.858')
  K=5*bo**3*F('.518')/lo**4; M=F('7.5')*E1/lo**4
  tmax=up((ep*u+n)/lo)
  assert tmax<F('.11')
  J1=F('2.5')*E1*(hi**3*(F(4,9)*hi*(1+2*bo/lo)**3+2*tmax)*tmax+bo**3*F('2.2'))+11*E1**2
  h1=down((L-5*hi*bo**4*h-bo**5*g-J1/(1-hi))/hi**5)
  if h1>h:continue
  def big(t):return h1-h*(1-t)**5-(K+M)*t-C(t,lo)
  T=tmax
  if big(tmax)>0:
   T=min(tmax,next((F(i,5000)for i in range(1,150)if big(F(i,5000))>0),tmax))
  ratio=(l/hi)**4
  def gain(x,y,r):
   w=r-4*m/l*min(6*y*ep,3*ep)
   assert w>0
   return down(5*w*ratio-K*(1-l*x+m))
  vals=[(x,y,gain(x,y,r))for x,y,r in rows]
  lines=[(s,min(k-s*y for x,y,k in vals))for s in slopes]
  debt2=5*U*T/(2*q0*lo**4)+M+F(40,9)*T*T/lo
  def margin(x,y,k):
   z=min((u*y+n)/lo,1/(3*lo))
   return max(c+s*x for s,c in lines)-debt2-60*T*z*z*(1/lo-2*z)
  low=min(margin(*row) for row in vals)
  if low<=0:print('FAIL',float(l),j,float(T),float(low),flush=True)
  best=min(best,low)
 print('a lower',float(l),'E cap',float(E),'minimum floor x 1e9',best*10**9//1,flush=True)
 return best
if __name__=='__main__':
 codes();cf()
 values=[check(F(i,2000),F(i+1,2000))for i in range(1636,1714)]
 assert min(x for x in values if x is not None)>F('.005')
 print('F44 short4 cut verified.')
