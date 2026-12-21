from reduced import *
from math import lcm
# Every row evaluated on the 44 probabilities has nonnegative sign.
def projections():
 with open("root.dat") as f:
  n,d,z=map(int,f.readline().split())
  assert z==10**8
  ks=[tuple([k[0]]+list(map(int,k[1:]))) for k in (s.split('+')for s in f.readline().split())]
  assert len(set(ks))==len(ks)==d
  co=np.zeros((n,d),dtype=np.int64)
  for t in range(7):
   j,m=map(int,f.readline().split()); assert t==j
   ix=list(map(int,f.readline().split()));assert len(set(ix))==len(ix)==m
   for h in range(n):
    w=list(map(int,f.readline().split()))
    assert len(w)==m and all(abs(x)<=2*z for x in w)
    co[h,ix]+=w
  assert not f.read().strip()
 U=np.loadtxt('maxima.txt',dtype=np.int64)
 assert U.shape==(7,n) and np.max(np.abs(U))<=720*100*2*z
 ex=[i for i,k in enumerate(ks) if k not in Keys]
 penalty=np.maximum(0,-co[:,ex]).sum(axis=1)
 cut=-co[:,[ks.index(k) for k in Keys]]*720
 cut[:,0]+=U.sum(axis=0)+720*penalty
 return cut,720*z
def rows(a,lo,hi):
 b=1-a
 v=list(base(a,lo,hi))
 c=np.array([comb(3,i)*a**i*b**(3-i)for i in range(4)])
 lam=c@L
 for y in [c@E[:4]-lam,c@E[1:]-lam]:v.extend([y,-y])
 v.append(F(27,2)*(O-E[2])-(45*lo-27)*(E[1]+E[3]))
 for n in (1,3,6,10,15):
  s=F(n,100)
  v.append(lam-(1-s)**4*E[4]-4*s*(1-s)**3*L[3])
  v.append(lam-(1-s)**4*E[0]-4*s*(1-s)**3*L[0])
 return np.array(v,dtype=object)
def matrix():
 # Exact monomial coefficients. There are no mixed a and (lo,hi) terms.
 cut,scale=projections()
 D=lcm(scale,7,10**8,3,400)
 def val(i,j,k):
  r=rows(F(i),F(j),F(k))*D
  assert all(int(x)==x and abs(int(x))<10**15 for x in r.flat)
  return np.vstack([r.astype(np.int64),cut*(D//scale)]).astype(object)
 a,b,c,d,e=[val(i,0,0)for i in range(5)]
 u,v,w,z,t=[val(0,j,k)-a for j,k in [(1,0),(0,1),(2,0),(1,1),(0,2)]]
 polys=[24*a,-50*a+96*b-72*c+32*d-6*e,35*a-104*b+114*c-56*d+11*e,
        -10*a+36*b-48*c+28*d-6*e,a-4*b+6*c-4*d+e,48*u-12*w,48*v-12*t,
        12*w-24*u,24*(z-u-v),12*t-24*v]
 return np.array(polys),24*D
