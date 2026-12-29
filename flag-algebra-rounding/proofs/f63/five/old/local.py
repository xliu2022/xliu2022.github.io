from itertools import permutations
from fractions import Fraction as Q
from math import prod
n=10
A=[[i,j,k,k,i+5,l+5] for i,j,k,l in permutations(range(5),4)]+[[i+5,j+5,k+5,k+5,i,l] for i,j,k,l in permutations(range(5),4)]
C=[188876622]+[80845031]*4+[0]+[121935813]*4
def D(x,i,j=None):
 v=0
 for p in A:
  if i not in p:continue
  h=p.copy();h.remove(i)
  if j is None: v+=p.count(i)*prod(x[k] for k in h)
  elif j in h:
   m=h.count(j);h.remove(j);v+=p.count(i)*m*prod(x[k] for k in h)
 return 360*v
ix=[i for i in range(10) if i!=5]
def mp(x):return [[D(x,i,j) for j in ix] for i in ix]
delta=200000
l=[max(x-delta,0) for x in C];u=[x+delta for x in C];u[0]+=delta
u[5]=0
L,U,M=mp(l),mp(u),mp(C)
import sympy as s
assert D(l,0)-D([x+delta*(1+(i==0)) for i,x in enumerate(C)],5)>37*10**42
err=max(sum(max(m-l,u-m) for m,l,u in zip(mrow,lrow,urow)) for mrow,lrow,urow in zip(M,L,U))
assert err<203*10**33
V=s.eye(9)[:,1:]-s.eye(9)[:,0]*s.ones(1,8)
K=V.T*(-s.Matrix(M)-39*10**34*s.eye(9))*V
assert all(K[:j,:j].det()>0 for j in range(1,9))
print('Local derivative > 0.037, Hessian error < 0.203, tangent eigenvalues < -0.187')
def density(x):
 return 360*sum(prod(x[i] for i in p) for p in A)
def vec(a,b,c):
 return [c]+[a]*4+[0]+[b]*4
x,y,t=s.symbols('x y t')
P=s.expand(density(vec(x,y,1-4*x-4*y)))
print('P =',s.factor(P))
R=6*t**7 - 18*t**6 + 14*t**5 + 47*t**4 - 150*t**3 + 184*t**2 - 126*t + 39
a=-(16*t**3 - 26*t**2 + 26)/(2*t**5 - 86*t**4 + 48*t**3 + 119*t**2 - 122*t - 91)
lo=s.Rational('1.5082660237873612093154174556173516264058')
hi=lo+s.Rational(1,10**40)
assert s.count_roots(R,lo,hi)==1
def poly(f):
 c=s.Poly(f,t).all_coeffs()[::-1]
 return [sum(v*(hi if bool(v<0)^j else lo)**i for i,v in enumerate(c)) for j in [0,1]]
def box(f):
 p,q=map(poly,s.cancel(f).as_numer_denom())
 assert q[0]*q[1]>0
 z=[v/w for v in p for w in q]
 return min(z),max(z)
for j in (x,y):
 f=s.cancel(s.diff(P,j).subs(y,t*x).subs(x,a))
 assert s.rem(f.as_numer_denom()[0],R,t)==0
 box(f)
bounds=[box(z) for z in (a,t*a,1-4*a-4*t*a)]
low,high=[vec(*r) for r in zip(*bounds)]
for r,l,h in zip(C,low,high):
 assert abs(r-10**9*l)<1 and abs(r-10**9*h)<1
assert 8991073600177990580<density(low)*10**20<=density(high)*10**20<8991073600177990581
print('Root and stationary point verified, 0.08991073600177990580 < optimum < 0.08991073600177990581.')
