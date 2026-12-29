"""Exact coefficient checks of the AA + AB repair inequality for F33."""
from fractions import Fraction as Q
import math, gzip, json, sys
from pathlib import Path
import numpy as np
from itertools import product
from collections import Counter
from roles import canonical, groups, E, V, edge, P, C
if not __debug__: raise RuntimeError("Require asserts")
ROOT=Path(__file__).resolve().parents[1]/'previous'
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
a0,t0,x0=Q('.24575'),Q('.3753'),Q('.16816')
radius=Q(sys.argv[1]) if len(sys.argv)>1 else Q('.005')
eta=Q(sys.argv[2]) if len(sys.argv)>2 else Q('.20')
w=max(x0+radius,Q('.18'))
assert x0+radius<=w
qA,qB,qC,p=[Q(r,10**30)for r in [245752693193964558698730951179,305329998821230738239468275932,187654007570781085920453219855,550742619792644655308429171315]]
qT=qC*2;f0=1-qA-qT;e=f0-qB
u0=e+qB*(1-p)**3;d0=qB*p*(1-p)**2;l0=qB*p*p*(1-p)
lam=720*qA**3*(d0*l0+u0*d0-u0*l0)
cen=qB*p/f0
z=[Poly({(j,):1})for j in range(10)]
a=a0+radius*(2*z[0]-1);t=t0+radius*(2*z[1]-1);m=1-a-t
u=m*z[2];D=[m*x for x in z[3:6]];L=[m*x for x in z[6:9]];h=m*z[9]
X=[D[i]+sum(L)-L[i]+h for i in range(3)]
Y=[L[i]+h for i in range(3)]
J=h-2*p*sum(Y)/3+p*p*sum(X)/3
Z=m-2*sum(X)/(3*p)+sum(Y)/(3*p**2)
G=Q(15,16)*e**4*(e*(1-e)+(5-6*e)*(Z-e))+Q(1,100)*(Z-e)**2
def scores(r):
 scale,_,_,U=json.load(gzip.open(ROOT/f'power{r}.json.gz','rt'))
 assert scale==10**13
 R=G+lam*J+30*r*a*t**3*sum(x*(m-x)for x in X)
 def feats(i,k):
  return [X[i]-cen*m,X[k]-cen*m,Y[3-i-k]-p*X[k],a-qA,t-qT]+([]if r else [m])
 for k in range(3):
  H=feats((k-1)%3,k);B=feats((k+1)%3,k)
  for M,s in zip(U,[X[k],m-X[k],t,a]):
   R+=Q(10,3*scale)*a**3*s*sum(H[i]*M[i][j]*B[j]for i in range(len(H))for j in range(len(H)))
 P2=[60*a**2*(u+D[i])*(sum(D)+sum(L)-D[i]-L[i])*(Y[i]**2+2*t*Y[i]+t**2*Q(2-r,2)) for i in range(3)]
 K=[30*a**4*u*u for d in D]
 av=(D[1]+D[2])/2
 extra2=120*(a**4*eta*(2*av*L[0]-2*av*u))
 extra3=0
 return [
  R+P2[1]+P2[2]+120*a**3*u*(D[0]*(h+t)+(L[1]**2+L[2]**2)/2)+K[0],
  R+P2[0]+60*a**3*(D[1]+D[2])*L[0]**2+K[1]+K[2]+120*a**4*u*(D[1]+D[2])+extra2,
  R+sum(K)+120*a**4*u*sum(L)+extra3]
import itertools as it
S=10**13
def bern(poly):
 # Exact rational conversion to bidegree (6,6) in a,t and simplex degree 4 in 8 column frequencies.
 N=math.comb
 mon=list(it.combinations_with_replacement(range(8),4)); idx={v:i for i,v in enumerate(mon)}
 arr=np.zeros((7,7,len(mon)),dtype=np.int64)
 assert sum(abs(v)for v in poly.values())<100
 for key,value in poly.items():
  i=key.count(0);j=key.count(1);f=tuple(h-2 for h in key if h>=2)
  assert len(f)<=4
  for tail in it.combinations_with_replacement(range(8),4-len(f)):
   T=tuple(sorted(tail+f))
   ratio=Q(math.factorial(4-len(f)),24)*math.prod(Q(math.factorial(T.count(k)),math.factorial(tail.count(k))) for k in range(8))
   arr[i,j,idx[T]]+=math.ceil(value*ratio*S)
 B=np.array([[60*N(i,j)//N(6,j) for j in range(7)] for i in range(7)],dtype=np.int64)
 for j in range(2):arr=np.moveaxis((np.moveaxis(arr,j,-1)@B.T+59)//60,-1,j)
 if int(sys.argv[4])==1:
  # Split both parameter intervals at 1/2 via exact de Casteljau.
  B=np.array([[N(i,j)*2**(6-i) for j in range(7)]for i in range(7)],np.int64)
  for q in range(2):
   T=np.moveaxis(arr,q,-1)
   arr=np.moveaxis((np.concatenate((T@B.T,T[...,::-1]@B.T),axis=-1)+63)//64,-1,q)
 return arr,mon,idx
def check(P,target):
 arr,mon,idx=bern(P)
 def split(i,j):
  # replace ith vertex by midpoint of edge ij
  return np.array([[idx[tuple(sorted([j if k>>l&1 and s==i else s for l,s in enumerate(t)]))]for k in range(16)]for t in mon])
 from functools import lru_cache
 split=lru_cache(maxsize=None)(split)
 def edges(i):
  return list(it.combinations(sorted(set(mon[i])),2))
 def cut(R,i,j):return (R[split(i,j)].sum(axis=1)+15)//16
 cap=math.floor((target-Q('.00000001'))*S)
 best=0;cnt=0;deep=0
 st=[(r,np.eye(8),0)for r in arr.reshape(-1,330)]
 while st:
  R,points,n=st.pop();deep=max(n,deep);cnt+=1
  k=int(R.argmax())
  if int(R[k])<cap:
   best=max(best,int(R[k]));continue
  es=edges(k)
  if not es or n>140:
   print('FAIL',mon[k],R[k]/S,cnt,n,points[mon[k][0]])
   return False
  a,b=max(es,key=lambda e:np.linalg.norm(points[e[0]]-points[e[1]]))
  mid=(points[a]+points[b])/2
  for i,j in ((a,b),(b,a)):
   Q0=points.copy();Q0[i]=mid
   st.append((cut(R,i,j),Q0,n+1))
 print('boxes',cnt,'depth',deep,'max',best/S,flush=True)
 return True
if __name__=='__main__':
 r=int(sys.argv[3]);k=int(sys.argv[4]);beta=Q(sys.argv[5])
 beta0=Q(sys.argv[6]) if len(sys.argv)>6 else beta
 target=Q(sys.argv[7])
 print('branch',r,'missing',k,'radius',radius,'eta',eta,'beta',beta,beta0,flush=True)
 qX=qB*p
 V=beta0*(X[0]-qX)**2+beta*((X[1]-qX)**2+(X[2]-qX)**2)
 V+=Q(sys.argv[8])*((a-qA)**2+(t-qT)**2)
 assert check(scores(r)[k-1]-V,target)
