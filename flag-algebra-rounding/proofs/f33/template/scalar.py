"""Exact Bernstein certificates for all 15 nonempty subsets."""
from fractions import Fraction as Q
import numpy as np
from math import comb,floor
from collections import Counter
if not __debug__:raise RuntimeError('Need assertions')
def aspoly(v):
 if isinstance(v,Poly):return v
 return Poly({():Q(v)}) if v else Poly()
class Poly(dict):
 def __add__(self,b):
  z=Poly(self)
  for t,r in aspoly(b).items():z[t]=z.get(t,0)+r
  return z
 __radd__=__add__
 def __neg__(self):return Poly({k:-v for k,v in self.items()})
 def __sub__(self,b):return self+-aspoly(b)
 def __rsub__(self,b):return aspoly(b)+-self
 def __mul__(self,b):
  z=Poly()
  for t,r in aspoly(b).items():
   for u,s in self.items():
    v=tuple(sorted(t+u))
    z[v]=z.get(v,0)+r*s
  return z
 __rmul__=__mul__
 def __truediv__(self,b):return self*Q(1,b)
 def __pow__(self,j):
  z=aspoly(1)
  for i in range(j):z=z*self
  return z
S=10**12
def bern(poly):
 A=np.zeros((5,5,3),dtype=object)
 for term,value in poly.items():
  A[term.count(0),term.count(1),term.count(2)]=value
 for i,n in enumerate([4,4,2]):
  B=np.array([[Q(comb(r,s),comb(n,s))for s in range(n+1)]for r in range(n+1)],dtype=object)
  A=np.moveaxis(np.moveaxis(A,i,-1)@B.T,-1,i)
 return A
def split(A,k):
 v=np.moveaxis(A,k,0)
 ll=[v[0]];rr=[v[-1]]
 while len(v)>1:
  v=(v[:-1]+v[1:])//2
  ll.append(v[0]);rr.append(v[-1])
 return [np.moveaxis(np.stack(w),0,k)for w in [ll,rr[::-1]]]
def positive(A,depth=0):
 if A.min()>0:
  counts[depth]+=1
  return True
 if A[::4,::4,::2].min()<=0 or depth>=30:return False
 k=max(range(3),key=lambda j:np.abs(np.diff(A,axis=j)).max())
 return all(positive(B,depth+1)for B in split(A,k))
def phi(z,h):
 return 3*(Q('.28')-Q('1.14')*z+h*z*z-Q('1.08')*Q('.009'))-Q('.001')
def test(lo,hi):
 global counts
 h=Q('.96') if hi<=Q('.31') else Q('1.22')
 assert hi<=Q('.31')or lo>=Q('.31')
 r=phi(max(lo,min(hi,Q('1.14')/(2*h))),h)
 assert 0<r<1
 A,T,U=[Poly({(k,):Q(1)})for k in range(3)]
 a=Q('.22575')+Q('.04')*A
 t=Q('.35530')+Q('.04')*T
 m=1-a-t
 y=m*U
 x=m-y
 sub=120*a*t*x*y
 coeffs=[
  bern((90*(1-lo)*a*a*y*y-Q('.82')*sub)*Q('.0065')),
  bern((30*a*t*t*y-Q('.68')*sub)*Q('.0021')*6),
  bern((6*m*t**3-Q('.50')*sub)*Q('.0021')*5),
  bern((t**4-Q('.095')*sub)*Q('.0021')*5)]
 base=bern(r*(x-Q('.16815824'))**2-Q('.0000001'))
 for j in range(1,16):
  lam=Q('.013') if j==1 else Q('.004') if j==8 else Q('.033') if (j&3)==3 else Q('.023')
  margin=base+lam*(lo-Q('.009'))-sum(c for k,c in enumerate(coeffs)if (j>>k)&1)
  assert abs(margin).max()<1
  vals=np.array([floor(S*v)for v in margin.flat],dtype=np.int64).reshape(margin.shape)
  if not positive(vals):
   return False
 return True
def main():
 global counts
 counts=Counter()
 def walk(lo,hi):
  if not test(lo,hi):
   assert hi-lo>Q('0.0001')
   walk(lo,(lo+hi)/2);walk((lo+hi)/2,hi)
  else:decomp.append((lo,hi))
 decomp=[]
 for l,h in zip([0,2,6,10,15,20,25,28,30,31,35,40,60],[2,6,10,15,20,25,28,30,31,35,40,60,100]):
  walk(Q(l,100),Q(h,100))
 print('PASS',len(decomp),'intervals,',sum(counts.values()),'Bernstein leaves, depth',max(counts))
 print('Endpoints',*[str(h)for l,h in decomp])
 q=Q
 x=q('0.305329998821230738239468275932')*q('0.550742619792644655308429171315')
 assert abs(x-q('.16815824'))+q('1e-21')<q('1e-8')
if __name__=='__main__':main()
