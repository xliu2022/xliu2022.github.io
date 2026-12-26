
"""Second box proof. Only Python integers, floor division and isqrt.
Checks the rational inequalities with a different subdivision from domain.cpp.
"""
from bisect import bisect_left
from math import isqrt
from pathlib import Path
import json,os,multiprocessing
if not __debug__:raise RuntimeError('assertions required')
S=10**10
def q(a,b=1000):
 assert a*S%b==0
 return a*S//b
def ceil(a,b):
 assert b>0
 return -((-a)//b)
def sq(a):return ceil(a*a,S)
def pw(a,n):return ceil(a**n,S**(n-1))
def mul(a,b):return ceil(a*b,S)
data=json.loads((Path(__file__).parent/'joint.json').read_text())
def idx(name,top,bot):
 grid=data[name]
 a=100*top
 j=max(1,bisect_left([m*bot for m in grid],a))
 assert grid[j-1]*bot<=a<=grid[j]*bot
 return [(j-1,grid[j]*bot-a),(j,a-grid[j-1]*bot)]
def check(l,u,g,h,d):
 # actual outside mass in [l,u], dispersion in [g,h]
 E=max(0,q(398,10000)-ceil(23*u,100))
 H=q(1727,10000)-245*l//1000-l*l//(8*S)-3*g*g//(5*S)
 if E>H:return True
 wh=S-l//9
 wl=S-ceil(u,9)
 tl=q(245)+l//4
 th=q(245)+ceil(u,4)
 rad=ceil(943*h,1000)
 pr=ceil(624*h,1000)
 r=wl-rad
 t=th+ceil(6*rad,5)
 if h*10>7*wl or 5*t>6*wl:return False
 R=r
 if 5*h<=2*wl:
  R=wl-pr
  assert t<=2*r
 assert r>0 and 16*pr<7*wl
 k=ceil((16*r*r+t*t)*S*S,32*r**3)
 x=3*g*g*S//(6*wh**2+4*wh*mul(g,q(943)))
 p=ceil(2*wh**9,S**6*(2*S*S+2*S*x+x*x))
 A=wh+min(ceil(th*5,6),rad)
 B=pw(wh+ceil(rad,8),8)
 intr=ceil((S+9*u)*9009*A**8,1000*S**8*9**8)
 core=intr+ceil(573*u*u,1000*S)
 Bidx=idx('beta',h,wl);Tidx=idx('ts',t,wl)
 def cap(D,bad):
  num=den=0
  for i,x in Bidx:
   for j,y in Tidx:
    row=data['caps'][i][j][bad]
    v=max((a*wh*D+2*b*u*wh**2//S+c*u*D) for a,b,c in row)
    # Restore at most one unit lost by flooring the linear coefficient.
    num+=x*y*(v+1)
    den+=x*y
  return ceil(num*D*wh**4,den*20000*S**6)
 n=14 if d<5 else 32 if d<9 else 64 if d<15 else 140
 # For p=a_i a_j in a subinterval use both endpoints in the concave bound.
 lo,hi=-pr,pr
 segments=[]
 for j in range(n):
  a=lo+(hi-lo)*j//n;b=lo+ceil((hi-lo)*(j+1),n)
  e=max(a,0,-b)
  x=max(0,th-6*a//5)
  maxh=ceil(x*(S//2+mul(wh+b,k)),R)
  pmin=max((wl-pr)**2//S,((wl+a)**2-max(0,ceil(7*h*h-18*e*e,14)))//S)
  pmax=sq(wh+b)
  assert 0<pmin<=pmax
  segments.extend([(maxh,pmin),(maxh,pmax)])
 def const(D):
  H0=max(ceil(D*((v-S)*a+ceil(3*D*S,8)),a*a) for v,a in segments)
  c0=mul(p,max(0,S+H0))
  return core+c0+ceil(2*D*A**7,5040*S**7)+ceil(D**3*(36*S+27*u),8*S**3)
 parts=[]
 for D in {E,H}:
  Z=const(D);U=cap(D,0);V=cap(D,1)
  if 102*max(Z+U,Z+ceil(58*(V+mul(u,B))+42*U,100))>=100*S:return False
  parts.append((Z,U,V))
 lo=-rad;hi=min(rad,ceil(5*th,6))
 for j in range(n):
  a=lo+(hi-lo)*j//n;b=lo+ceil((hi-lo)*(j+1),n)
  e=max(a,0,-b)
  sh=max(0,h*h-9*e*e//8)
  sl=max(0,g*g-ceil(9*max(a*a,b*b),8))
  m=wh-a//8
  bound=min(A,m+1+isqrt(ceil(7*sh,8)))
  v=min(q(600),max(0,(tl-ceil(6*b,5))*S//bound))
  denom=6*m*m+4*m*rad
  J=min(B,ceil(m**8*denom,S**7*(denom+3*sl)))
  phi=v*(2*S-v)
  f=v*v*(16*S*S+v*v)
  # exactly combine coefficients with the reserves at the two kinds of words
  for Z,U,V in parts:
   val=Z+V+mul(u,J)+ceil((U-V-mul(u,J))*phi,2*S*S)+ceil(u*(B-J)*f,64*S**5)
   if 102*val>=100*S:return False
 return True
def tree(a):
 todo=[(a*S//120,(a+1)*S//120,0,q(540),0)]
 cnt=dep=0
 while todo:
  l,u,g,h,d=todo.pop()
  cnt+=1;dep=max(dep,d)
  if check(l,u,g,h,d):continue
  assert d<36,(l,u,g,h)
  if 3*(u-l)>h-g:
   m=(l+u)//2;todo.extend([(l,m,g,h,d+1),(m,u,g,h,d+1)])
  else:
   m=(g+h)//2;todo.extend([(l,u,g,m,d+1),(l,u,m,h,d+1)])
 return cnt,dep
if __name__=='__main__':
 assert 245*600*8+600**2>172700*8 and 3*540**2>5*172700
 with multiprocessing.get_context('fork').Pool(min(48,int(os.getenv('OMP_NUM_THREADS','24'))))as p:
  r=p.map(tree,range(72),chunksize=1)
 print('PASS second proof, boxes',sum(x for x,d in r),'max depth',max(d for x,d in r))

