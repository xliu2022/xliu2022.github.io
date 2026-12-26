"""A second evaluation of (17) using exact fractions, independent of another.py.
Only sqrt uses an outward approximation, checked by squaring. Optional gmpy2 speeds up this test.
"""
import json, os, math, multiprocessing as mp
from pathlib import Path
try:
 from gmpy2 import mpq as Q
except ImportError:
 from fractions import Fraction as Q
if not __debug__:raise RuntimeError('checks required')
db=json.loads((Path(__file__).parent/'joint.json').read_text())
def root(x):
 intype=type(Q(0))
 assert type(x) is intype
 v=Q(1+math.isqrt(int(x*10**20)),10**10)
 assert x>=0 and v*v>=x
 return v
rad=Q(936,1000)
alpha=Q(613,1000)
b=Q(6,5)
theta0=Q(245,1000)
Rmax=Q(8064,1000)
goal=Q(8000,8173)
def grid(t,k):
 t*=100
 a=db[k]
 j=next(i for i in range(len(a)-1)if a[i]<=t<=a[i+1])
 v=(t-a[j])/(a[j+1]-a[j])
 return [(j,1-v),(j+1,v)]
def cover(z,w,s,T,D):
 X,Y,Z=D*D*w**4/2,z*D*w**5,z*D**2*w**3/2
 v0=v1=Q(0)
 for j,x in grid(s/w,'beta'):
  for k,y in grid(T/w,'ts'):
   bad,good=db['caps'][j][k]
   v0+=x*y*max(a*X+c*Y+d*Z for a,c,d in good)
   v1+=x*y*max(a*X+c*Y+d*Z for a,c,d in bad)
 return v0/10000,v1/10000
def pieces(l,h,n):
 step=(h-l)/n
 for i in range(n):
  r=l+step
  yield l,r,max(l,Q(0),-r),max(-l,r)
  l=r
def bound(u,z,r,s,n):
 # z0 in [u,z], actual dispersion in [r,s]. All values are rational.
 Dmin=max(Q(0),Q('.035')-Q('.24')*z)
 Dmax=Q('.124')-theta0*u-u*u/8-Q('.6')*r*r
 if Dmin>Dmax:return True
 w,W=1-z/8,1-u/8
 low,high=theta0+u/4,theta0+z/4
 T=high+b*s*rad
 rho=w-rad*s
 star=w-alpha*s if 5*s<=2*w else rho
 assert T<=Q('1.2')*w and s<=Q('.7')*w and 7*alpha*s<3*w
 if star!=rho:assert T<=2*rho
 # (11) use outward bounds on p' from the entire subinterval.
 K=(Q(1,2)+(T/rho)**2/32)/rho
 A=W+min(rad*s,high/b)
 terms=[]
 for l,h,m,j in pieces(-alpha*s,min(alpha*s,high/b),n):
  M=(high-b*l)*(Q(1,2)+K*(W+h))/star
  p=max((w-alpha*s)**2,(w+l)**2-max(0,s*s/2-Q(4,3)*m*m))
  assert 0<p<=(W+h)**2
  for t in (p,(W+h)**2):terms.append(((1-M)/t,Q(3,8)/t**2))
 X=r*r/(2*W*W+4*W*rad*s/3)
 P=W**8/(1+X+X*X/2)
 Bstar=(W+rad*s/7)**7
 checks=[]
 for D in [Dmin,Dmax]:
  # all entries in cover are positive, use lower w for grid arguments but upper W for weights
  G,B=cover(z,W,s*W/w,T*W/w,D)
  k=min(a-D*y for a,y in terms)
  c=P*max(0,1-D*k)+(1+8*z)*Rmax*(A/8)**7+D*A**6/360
  c+=D**3*(8+4*z)/3+Q('.588')*z*z
  if c+max(B,Q('.58')*(G+z*Bstar)+Q('.42')*B)>=goal:return False
  checks.append((c,G,B))
 for l,h,m,j in pieces(-rad*s,min(rad*s,high/b),n):
  M=W-l/7
  v=max(Q(0),s*s-8*m*m/7)
  V=max(Q(0),r*r-8*j*j/7)
  d=min(Q('.6'),max(0,low-b*h)/min(A,M+root(6*v/7)))
  J=min(Bstar,M**7/(1+V/(2*M**2+4*M*rad*s/3)))
  U=d-d*d/2
  F=d*d/4+d**4/64
  for c,G,B in checks:
   assert all(type(y) is type(Q(0)) for y in (c,G,B,J,U,F))
   if c+(1-U)*(G+z*J)+U*B+z*(Bstar-J)*F>=goal:return False
 return True
def job(i):
 todo=[(Q(i,400),Q(i+1,400),Q(0),Q('.46'),0)]
 cnt=0
 while todo:
  a,c,f,g,t=todo.pop()
  cnt+=1
  if bound(a,c,f,g,48 if t<6 else 96 if t<12 else 180):continue
  assert t<27,(a,c,f,g)
  if g-f>4*(c-a):
   d=(f+g)/2
   todo.extend([(a,c,f,d,t+1),(a,c,d,g,t+1)])
  else:
   d=(a+c)/2
   todo.extend([(a,d,f,g,t+1),(d,c,f,g,t+1)])
 return cnt
if __name__=='__main__':
 assert Q('.6')*Q('.46')**2>Q('.124')
 assert theta0*Q('.42')+Q('.42')**2/8>Q('.124')
 with mp.get_context('fork').Pool(min(48,int(os.getenv('OMP_NUM_THREADS','24'))))as pool:
  a=pool.map(job,range(168),chunksize=1)
 print('PASS second bound on (17), rational boxes',sum(a))

