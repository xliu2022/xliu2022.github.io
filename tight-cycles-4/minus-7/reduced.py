import numpy as np
from fractions import Fraction as F
from math import comb
import itertools as it
Keys=[('one',)]+[('l',i)for i in range(4)]+[('p',i,j)for i in range(4)for j in range(i,4)]+[('u',i)for i in range(5)]+[('joint',j,i,k)for j in range(2)for i in range(j,j+3)for k in range(4)]
B=dict(zip(Keys,np.eye(len(Keys),dtype='int64')))
O=B['one',]
L=np.array([B['l',i]for i in range(4)])
P=np.array([[B['p',min(i,j),max(i,j)]for j in range(4)]for i in range(4)])
E=np.array([B['u',i]for i in range(5)])
def base(a,lo,hi):
 # binary rationals via Fraction for checking, machine floats for search
 rat=isinstance(a,F)
 b=1-a
 Q=F if rat else lambda n,d:n/d
 mn,mx=Q(3,7),Q(43,100)
 c=np.array([comb(3,i)*a**i*b**(3-i)for i in range(4)])
 nc=np.array([comb(4,i)*a**i*b**(4-i)for i in range(5)])
 lam=c@L
 v=[lam-mn*O,mx*O-lam,nc@E-lam,lam-nc@E,lam-E[0],lam-E[4],
    nc[2]*E[2]-Q(9,25)*O,b*L[1]-a*L[2],L[1]-lo*O,hi*O-L[1]]
 for i in range(4):
  for t,T in [(L[i],P[i]),(O-L[i],L-P[i])]:
   v.extend([c@T-mn*t,mx*t-c@T,b*T[1]-a*T[2],hi*t-T[1],T[1]-lo*t])
  for h in range(1,20):
   g=Q(h,20);v.append(P[i,i]-2*g*L[i]+g*g*O)
 lob=[0,lo,0,0];hib=[Q(7,10),hi,1,Q(7,10)]
 for i in range(4):
  v.extend([hib[i]*O-L[i],L[i]-lob[i]*O])
  for j in range(i,4):
   for x,u in [(lob[i],1),(hib[i],-1)]:
    for y,w in [(lob[j],1),(hib[j],-1)]:v.append(u*w*(P[i,j]-x*L[j]-y*L[i]+x*y*O))
 for j in range(2):
  for i in range(j,j+3):
   J=np.array([B['joint',j,i,k]for k in range(4)])
   for f,H,y in [(L[i],J,P[1,i]),(O-L[i],E[j:j+4]-J,L[1]-P[1,i])]:
    v.extend([c@H-mn*f,mx*f-c@H,H[2-j]-y,(b*H[1]-a*H[2])if j else(a*H[2]-b*H[1])])
    for t in H:v.extend([t,f-t])
 return np.array(v)
