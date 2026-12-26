"""Rational intervals for the aggregate repair inequality."""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import bisect,json,sys,time
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent
data=json.loads((here/'caps.json').read_text())
data['Y']=json.loads((here/'stars.json').read_text())
grid=[Q(x,100) for x in data['beta']]
assert grid[0]==0 and grid[-1]==Q('.7')
assert all(len(row)==len(grid) and all(i<j for i,j in zip(row,row[1:]))for row in data.values())
T=Q('.24')
S=Q('.47')
goal=Q('.035')
charge=Q('2.647')
P=Q('.936')
C=Q('1.225')
def basic():
 assert T/(1+P*S)>Q(1,6)
 assert (Q('.239')*P-Q('.210'))**2<4*Q('.210')*P*(T-Q('.239'))
 assert P**2>Q(7,8) and C**2>Q(12,8) and Q('.457')**2>Q(1,3)-Q(1,8)
 assert charge>21*Q('8.064')/64
 assert goal/T<Q('.18') and S/(1-Q('.18')/8)<Q('.5') and T/(1-Q('.18')/8)<Q('.27')
 assert T/(1-Q('.18')/8)<Q(1,4)
 assert Q('8.064')*21*Q('1.47')**5/8**7<Q('.0006')
 for n,p1 in [(7,Q(0)),(5,C)]:
  R=[Q(1)]
  for k in range(1,n+1):R.append((p1*R[-1]+sum(R[:-1]))/k)
  h=5 if n==7 else 3
  tail=sum((n+1-i)*R[i]*S**(i-h)for i in range(h,n+1))
  print(n,'Newton bounds',R,'tail',tail,float(tail))
  assert tail<(Q('2.4') if n==7 else 8)
 # The sphere s=.47 is below all feasible e7 values, even before optimization.
 for i in range(180):
  z=Q(i,1000);w=1-(z+Q('.001'))/8
  gap=(3*w**5-Q(5,3)*(1-z/8)**4*S+Q('.5')*w**3*S**2-Q('2.4')*S**3)*S**2
  assert gap>charge*(z+Q('.001'))**2+Q('10.59')*(goal-z*T)+Q('8.064')*(Q(3,8))**6
 print('PASS interior')
@lru_cache(None)
def linear(s):
 j=max(1,bisect.bisect_left(grid,s))
 t=(s-grid[j-1])/(grid[j]-grid[j-1])
 assert 0<=t<=1
 return {k:(v[j-1]*(1-t)+v[j]*t)/10000 for k,v in data.items() if k!='beta'}
@lru_cache(None)
def base(a,b,h):
 # s <= h, z in [a,b]
 v=1-a/8;w=1-b/8
 p=linear(h/w)
 c=3*w**5-Q(5,3)*v**4*h+Q('.5')*w**3*h**2-Q('2.4')*h**3-Q('.0006')
 # derivative in h of the preceding expression is negative
 assert Q(5,3)*v**4>w**3*h and c>0
 g=6*w**5-5*C*h*v**4-2*h*h*v**3-8*h**3
 F=p['N']*v**6
 single=F+(v+P*h)**6/90
 return c,g-p['B']*v**5,p['Y']*v**4,4*(v+Q('.457')*h)**3+p['M']*v**3,p['X']*v**4,p['SX']*v**3/2+24*T/6,single
def proof():
 start=time.time();basic()
 total=0;depth=0
 def rec(a,b,l,h,d,e,i):
  nonlocal total,depth
  if d+a*T>goal:return
  total+=1;depth=max(depth,i)
  b=min(b,(goal-d)/T);e=min(e,goal-a*T)
  c,g,y,m,x,f,single=base(a,b,h)
  moment=min(2*T,T+2*e/T)
  B=g-y*moment-(m+24*moment+4*e)*e/2
  Z=max(0,7-single-(x+f*moment+12*e)*e)/2-charge*b
  if c*l*l+B*(d if B>0 else e)+Z*(a if Z>0 else b)>0:return
  if B>0 and Z>0:return
  r=b-a,h-l,5*(e-d)
  if max(r)<Q(1,10**8):
   print('stuck',list(map(float,[a,b,l,h,d,e,B,Z,c])))
   raise ArithmeticError
  if max(r)==r[0]:
   u=(a+b)/2
   rec(a,u,l,h,d,e,i+1);rec(u,b,l,h,d,e,i+1)
  elif max(r)==r[1]:
   u=(l+h)/2
   rec(a,b,l,u,d,e,i+1);rec(a,b,u,h,d,e,i+1)
  else:
   u=(d+e)/2
   rec(a,b,l,h,d,u,i+1);rec(a,b,l,h,u,e,i+1)
 rec(Q(0),goal/T,Q(0),S,Q(0),goal,0)
 print('PASS',goal,T,'boxes',total,'max depth',depth,'cache',base.cache_info(),'seconds',round(time.time()-start,2))
if __name__=='__main__':proof()
