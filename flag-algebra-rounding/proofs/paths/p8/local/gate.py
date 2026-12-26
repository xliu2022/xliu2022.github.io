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
T=Q('.23')
S=Q('.47')
goal=Q('.0398')
charge=Q('3.115')
P=Q('.943')
C=Q('1.248')
def basic():
 assert P**2>Q(8,9) and C**2>Q(14,9) and Q('.373')**2>Q(1,4)-Q(1,9)
 assert charge>28*Q('9.009')/81
 assert goal/T<Q('.18') and S/(1-Q('.18')/9)<Q('.5') and T/(1-Q('.18')/9)<Q('.27')
 assert T/(1-Q('.18')/9)<Q(1,4)
 assert Q('9.009')*28*Q('1.47')**6/9**8<Q('.0001')
 for n,p1 in [(8,Q(0)),(6,C)]:
  R=[Q(1)]
  for k in range(1,n+1):R.append((p1*R[-1]+sum(R[:-1]))/k)
  h=5 if n==8 else 3
  tail=sum((n+1-i)*R[i]*S**(i-h)for i in range(h,n+1))
  print(n,'Newton bounds',R,'tail',tail,float(tail))
  assert tail<(Q('2.4') if n==8 else 8)
 # The sphere s=.47 is below all feasible e8 values, even before optimization.
 for i in range(180):
  z=Q(i,1000);w=1-(z+Q('.001'))/9
  gap=(Q('3.5')*w**6-2*(1-z/9)**5*S+Q('.625')*w**4*S**2-Q('2.4')*S**3)*S**2
  assert gap>charge*(z+Q('.001'))**2+Q('12.46')*(goal-z*T)+Q('9.009')*(Q(3,9))**7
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
 v=1-a/9;w=1-b/9
 p=linear(h/w)
 c=Q('3.5')*w**6-2*v**5*h+Q('.625')*w**4*h**2-Q('2.4')*h**3-Q('.0001')
 # derivative in h of the preceding expression is negative
 assert 2*v**5>Q('1.25')*w**4*S and c>0
 g=7*w**6-6*C*h*v**5-Q('2.5')*h*h*v**4-8*h**3
 d0=T/(v+P*h)
 assert 0<d0<Q(1,4)
 u=d0*(1-d0)
 A=8*(v+P*h/8)**7
 F=p['N']*v**7
 single=max(F,A-u*(A-F))+(v+P*h)**7/560
 return c,g-p['B']*v**6,p['Y']*v**5,5*(v+Q('.373')*h)**4+p['M']*v**4,p['X']*v**5,p['SX']*v**4/2+87*T/6,single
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
  B=g-y*moment-(m+87*moment+Q('15.5')*e)*e/2
  Z=max(0,8-single-(x+f*moment+Q('43.5')*e)*e)/2-charge*b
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
