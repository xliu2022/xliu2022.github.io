from rows import matrix
import json,sys
import numpy as np
from math import comb
def majorant():
 # Coefficients in the degree-four Bernstein basis times 10^6.
 L=[149224,-524960,2566826,-3505149,5923939]
 D=[x-(1000000 if j==2 else 0)for j,x in enumerate(L)]
 T=[3*x-1000000 for x in L]
 def restrict(x):
  a=[];b=[]
  while x:
   a.append(x[0]<<(len(x)-1));b.append(x[-1]<<(len(x)-1))
   x=[u+v for u,v in zip(x,x[1:])]
  return a,b[::-1]
 def test(d,t,k):
  if min(d)>=0 or min(t)>=0:return 1
  assert k>0,(d,t)
  return sum(test(*pair,k-1)for pair in zip(restrict(d),restrict(t)))
 print('quartic majorant, subintervals',test(D,T,36))
# Each leaf uses two lists of nonnegative integer row multipliers, interpolated linearly in a.
N=1000000
def coeffs(A,B,l,h):
 # Bernstein ordinates at index i on [A/N,B/N], scaled by 12 N^4
 # of 1,a,a^2,a^3,a^4,lo,hi,lo^2,lo*hi,hi^2
 assert all(isinstance(u,int)for u in [A,B,l,h])
 z=[]
 for i in range(5):
  v=[(12//comb(4,k))*N**(4-k)*sum(comb(i,j)*comb(4-i,k-j)*A**(k-j)*B**j for j in range(k+1))for k in range(5)]
  v.extend(12*N**2*u for u in (l*N,h*N,l*l,l*h,h*h))
  z.append(v)
 return z
def verify(cert):
 M,scale=matrix()
 D,R,K=M.shape
 ymin=1;total=0;maxsz=0
 def combine(rows):
  nonlocal maxsz
  maxsz=max(maxsz,len(rows))
  assert rows and all(type(i)==type(m)==int and 0<=i<R and m>0 for i,m in rows)
  mat=M[:,[i for i,m in rows]].transpose(0,2,1).astype(object)
  return mat@np.array([m for i,m in rows],object)
 def node(c,A,B,l,h):
  nonlocal ymin,total
  if c[0]=='a':
   _,p,x,y=c
   assert A<p<B
   node(x,A,p,l,h);node(y,p,B,l,h)
  elif c[0]=='q':
   _,p,x,y=c
   assert l<p<h
   node(x,A,B,l,p);node(y,A,B,p,h)
  else:
   x,y=c
   u=np.array(coeffs(A,B,l,h),object)
   X=u@combine(x);Y=u@combine(y)
   for i in range(6):
    v=(5-i)*X[min(i,4)]+i*Y[max(i-1,0)]
    upper=v[0]+sum(max(0,t)for t in v[1:])
    assert upper<0,(A,B,l,h,i,upper)
    ymin=min(ymin,-upper/(60*N**4*scale*sum(m for rows in c for j,m in rows)))
   total+=1
 node(cert,370000,630000,0,800000)
 print('rectangles',total,'max active rows per endpoint',maxsz,'min normalized margin (display only)',ymin)
if __name__=='__main__':
 assert __debug__
 majorant()
 if len(sys.argv)>1:verify(json.load(open(sys.argv[1])))
