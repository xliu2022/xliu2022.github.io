"""Exact scalar matrix bounds for HM. No numerical solver or external data."""
from fractions import Fraction as F
from math import comb
import numpy as np
from itertools import product
if not __debug__:raise RuntimeError('Need assertions')
def p(x):
 if isinstance(x,P):return x
 return P({():F(x)}) if x else P()
class P(dict):
 def __add__(self,b):
  c=P(self)
  for k,v in p(b).items():c[k]=c.get(k,0)+v
  return c
 __radd__=__add__
 def __neg__(self):return P({k:-v for k,v in self.items()})
 def __sub__(self,v):return self+-p(v)
 def __rsub__(self,v):return -self+v
 def __mul__(self,b):
  c=P()
  for k,v in self.items():
   for j,u in p(b).items():
    t=tuple(sorted(k+j));c[t]=c.get(t,0)+v*u
  return c
 __rmul__=__mul__
 def __pow__(self,n):
  c=p(1)
  for _ in range(n):c=c*self
  return c
 def __truediv__(self,n):return self*F(1,n)
S=10**11
def form(sign,orientation,on,J0,J):
 A,T,B,H,V,x,y,c=[P({(j,):F(1)})for j in range(8)]
 a=F('.228')+F('.036')*A;t=F('.356')+F('.038')*T
 m=1-a-t
 b=sign*F('.04421')*B
 k=(t-b)/2
 w=H*F('.014')
 d=k+orientation*w;n=t-d;z=k-w-V*(F('.014')-w)
 l,h=(d-z)/2,(d+z)/2
 i,j=(n+b+z)/2,(n-b-z)/2
 q=F('.16815824')+x;X=F('.16815824')+y;g=F('.09261191')+F('.55')*(x+y)+c
 r=m-q;s=X-g
 alpha=l*l+h*h+2*(l*j+h*i)
 TT=l*j*j+h*i*i;U=i*j*n;VV=l*l*i+h*h*j
 A0=(r-s)*(2*(n+g)*(q-g+s)-i*i-j*j-2*n*g-g*g-2*d*s-a*(r-s)/2)
 main=12*(r*q*alpha-r*TT+(r-q)*U+r*VV+on*a*A0)
 aa=F('.0053')
 AA=6*aa*(F('.264')+aa)*r**2+12*(aa**3*r+aa**2*(F('.264')+d)*r+aa**4)
 MM=(F('.00086')-2*J0)*6*(2*(a+t)*r+2*n*q+n*n)
 # Third-order terms are bounded separately.
 cubic=on*a*((F('2.2275')*(x+y)+F('13.95')*c)*(x+y)**2-(15*(x+y)+60*c)*c*c)
 slack=main-AA-MM-cubic-on*(F('.62')*(x+y)**2+F('2.95')*c*c)
 slack+=F('.05')/(30*J)*((a-F('.24575269'))**2+(t-F('.37530802'))**2)
 slack+=F('.111')/(30*J)*y*y+F('.269')/(30*J)*(b*b/4-(F('.00086')-2*J0)/F('.356')*sign*b)
 return slack
def bern(P0,n):
 deg=[max(k.count(i)for k,v in P0.items()if v)for i in range(n)]
 assert max(deg)<=4
 shape=tuple(i+1 for i in deg)
 A=np.zeros(shape+(4,4),dtype=np.int64)
 assert len(P0)<10000
 for k,v in P0.items():
  if not v:continue
  tail=[i-n+1 for i in k if i>=n]
  assert len(tail)<=2
  i,j=(tail+[0,0])[:2]
  x=tuple(k.count(i)for i in range(n))
  A[x+(i,j)]=A[x+(j,i)]=round(v*S/(1 if i==j else 2))
 assert np.max(abs(A))<10**14
 for axis,d in enumerate(deg):
  M=np.array([[12*comb(i,j)//comb(d,j)for j in range(d+1)]for i in range(d+1)],dtype=np.int64)
  B=np.moveaxis(A,axis,-1)
  A=np.moveaxis((B@M.T)//12,-1,axis)
  assert np.max(abs(A))<10**14
 return A
def children(A,i):
 d=A.shape[i]-1
 M=np.array([[comb(k,j)*2**(d-k)for j in range(d+1)]for k in range(d+1)],dtype=np.int64)
 B=np.moveaxis(A,i,-1)
 return np.moveaxis((B@M.T)//(2**d),-1,i),np.moveaxis((B[...,::-1]@M.T)//(2**d),-1,i)
def pos(R):
 # Fraction-free elimination, only leading pivots.
 m=R.tolist()
 den=1
 for i in range(4):
  x=m[i][i]
  if x<=0:return False
  for j in range(i+1,4):
   for k in range(i+1,4):
    m[j][k]=(m[j][k]*x-m[j][i]*m[i][k])//den
  den=x
 return True
def check(A):
 # Entry errors are below 2500 after conversion and below 3000 after splitting.
 count=0
 from functools import lru_cache
 @lru_cache(maxsize=100000)
 def checkrow(raw):
  return pos(np.frombuffer(raw,dtype=np.int64).reshape(4,4))
 def recur(B,dep):
  nonlocal count
  count+=1
  assert sum(dep)<=90
  for m in B.reshape(-1,4,4):
   if not checkrow(m.tobytes()):break
  else:return
  if sum(dep)>=90:raise RuntimeError((dep,m/S))
  # Floating point steers the subdivision only.
  v=np.linalg.eigh(m/S)[1][:,0]
  raw=v@B@v
  weights=[(np.abs(np.diff(raw,2,axis=i))).max() if q>2 else 0. for i,q in enumerate(B.shape[:5])]
  idx=max(range(5),key=lambda i:weights[i])
  dep[idx]+=1
  for C in children(B,idx):recur(C,dep)
  dep[idx]-=1
 recur(A,[0]*5)
 return count
def run():
 u=F('.00086'); eta=F('.001067'); d=F('.1433'); O=F('.00259')
 assert (O+eta)/(2*(d-(O+eta)/d))<F('.026')
 assert (O+u)/(2*(F('.151')-(O+u)/F('.151')))<F('.014')
 assert 2*(F('.026')+F('.00845'))+F('.00271')<F('.332')-F('3.465')*F('.02933')-F('2.208')*F('.00271')
 assert 2*u<(F('.04421')-F('.00271'))**2
 assert 30*F('.264')*F('.0297')+F('.112')<F('.358')
 assert (F('.111')*F('.112')+2*F('.05')*F('.051'))*F('1e-16')/(F('.001')*F('.003'))<F('1e-10')

 for step,sign,ori,on in product(range(1,6),[1,-1],[1,-1],[1,0]):
  A=bern(form(sign,ori,on,F(step-1,10000),min(F('.00043'),F(step,10000))),5)
  n=0
  for i in range(1,23):
   lo=F(i-1,4000);hi=min(F(i,4000),F('.0053'))
   M=A.copy()
   M[...,0,0]-=int(S*(F('.0082')-F('1.2')*lo))
   M[...,1,1]+=S*F('.0296')//hi
   M[...,3,3]+=S*F('.195')//hi
   M-=np.eye(4,dtype=np.int64)*120000
   n+=check(M)
  print('PASS joint',step,sign,ori,on,n,flush=True)
if __name__=='__main__':run()
