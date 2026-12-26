"""Integer intervals with directed rounding."""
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
 E=max(0,q(350,10000)-ceil(24*u,100))
 H=q(1240,10000)-245*l//1000-l*l//(8*S)-3*g*g//(5*S)
 if E>H:return True
 wh=S-l//8
 wl=S-ceil(u,8)
 tl=q(245)+l//4
 th=q(245)+ceil(u,4)
 rad=ceil(936*h,1000)
 pr=ceil(613*h,1000)
 r=wl-rad
 t=th+ceil(6*rad,5)
 if h*10>7*wl or 5*t>6*wl:return False
 R=r
 if 5*h<=2*wl:
  R=wl-pr
  assert t<=2*r
 assert r>0 and 7*pr<3*wl
 k=ceil((16*r*r+t*t)*S*S,32*r**3)
 x=3*g*g*S//(6*wh**2+4*wh*mul(g,q(936)))
 p=ceil(2*wh**8,S**5*(2*S*S+2*S*x+x*x))
 A=wh+min(ceil(th*5,6),rad)
 B=pw(wh+ceil(rad,7),7)
 intr=ceil((S+8*u)*8064*A**7,1000*S**7*8**7)
 core=intr+ceil(588*u*u,1000*S)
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
  return ceil(num*D*wh**3,den*20000*S**5)
 n=40 if d<5 else 80 if d<10 else 140
 # For p=a_i a_j in a subinterval use both endpoints in the concave bound.
 lo,hi=-pr,pr
 segments=[]
 for j in range(n):
  a=lo+(hi-lo)*j//n;b=lo+ceil((hi-lo)*(j+1),n)
  e=max(a,0,-b)
  x=max(0,th-6*a//5)
  maxh=ceil(x*(S//2+mul(wh+b,k)),R)
  pmin=max((wl-pr)**2//S,((wl+a)**2-max(0,ceil(3*h*h-8*e*e,6)))//S)
  pmax=sq(wh+b)
  assert 0<pmin<=pmax
  segments.extend([(maxh,pmin),(maxh,pmax)])
 def const(D):
  H0=max(ceil(D*((v-S)*a+ceil(3*D*S,8)),a*a) for v,a in segments)
  c0=mul(p,max(0,S+H0))
  return core+c0+ceil(2*D*A**6,720*S**6)+ceil(D**3*(8*S+4*u),3*S**3)
 parts=[]
 for D in {E,H}:
  Z=const(D);U=cap(D,0);V=cap(D,1)
  if 8173*max(Z+U,Z+ceil(58*(V+mul(u,B))+42*U,100))>=8000*S:return False
  parts.append((Z,U,V))
 lo=-rad;hi=min(rad,ceil(5*th,6))
 for j in range(n):
  a=lo+(hi-lo)*j//n;b=lo+ceil((hi-lo)*(j+1),n)
  e=max(a,0,-b)
  sh=max(0,h*h-8*e*e//7)
  sl=max(0,g*g-ceil(8*max(a*a,b*b),7))
  m=wh-a//7
  bound=min(A,m+1+isqrt(ceil(6*sh,7)))
  v=min(q(600),max(0,(tl-ceil(6*b,5))*S//bound))
  denom=6*m*m+4*m*rad
  J=min(B,ceil(m**7*denom,S**6*(denom+3*sl)))
  phi=v*(2*S-v)
  f=v*v*(16*S*S+v*v)
  # exactly combine coefficients with the reserves at the two kinds of words
  for Z,U,V in parts:
   val=Z+V+mul(u,J)+ceil((U-V-mul(u,J))*phi,2*S*S)+ceil(u*(B-J)*f,64*S**5)
   if 8173*val>=8000*S:return False
 return True
def tree(a):
 todo=[(a*S//120,(a+1)*S//120,0,q(540),0)]
 cnt=dep=0
 while todo:
  l,u,g,h,d=todo.pop()
  cnt+=1;dep=max(dep,d)
  if check(l,u,g,h,d):continue
  assert d<23,(l,u,g,h)
  if 3*(u-l)>h-g:
   m=(l+u)//2;todo.extend([(l,m,g,h,d+1),(m,u,g,h,d+1)])
  else:
   m=(g+h)//2;todo.extend([(l,u,g,m,d+1),(l,u,m,h,d+1)])
 return cnt,dep
if __name__=='__main__':
 assert 245*600*8+600**2>124000*8 and 3*540**2>5*124000
 with multiprocessing.get_context('fork').Pool(min(48,int(os.getenv('OMP_NUM_THREADS','24'))))as p:
  r=p.map(tree,range(72),chunksize=1)
 print('PASS eight-cycle bound, boxes',sum(x for x,d in r),'max depth',max(d for x,d in r))

