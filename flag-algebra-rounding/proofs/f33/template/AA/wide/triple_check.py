"""Independent, exact, coefficientwise check of the three-row graphon bound."""
from fractions import Fraction as Q
from itertools import product,permutations,combinations,combinations_with_replacement
from math import factorial,prod,comb
from pathlib import Path
import gzip,json
from collections import Counter
if not __debug__:raise RuntimeError("Do not set -O")
def norm(t):
 return factorial(len(t))//prod(factorial(z) for z in Counter(t).values())
def gram(R,margin):
 n=len(R)
 assert all(len(row)==n for row in R)
 B=[[int(R[i][j])-(margin if i==j else 0) for j in range(n)] for i in range(n)]
 assert all(type(R[i][j])==int and R[i][j]==R[j][i] and abs(R[i][j])<10**14 for i in range(n) for j in range(n))
 div=1
 for i in range(n):
  new=B[i][i]
  assert new>0
  for j in range(i+1,n):
   for k in range(i+1,n):
    r=B[j][k]*new-B[j][i]*B[i][k]
    assert not r%div
    B[j][k]=r//div
  div=new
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
def maps():
 # a clique, c and d independent, u the independent columns. AB is free.
 H={(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)}
 cs=Counter()
 for t in product('acdu',repeat=6):
  if any(((i,j) in H)!=(s in ['aa','ac','ad','cd'])for i,j in combinations(range(6),2)if (s:=''.join(sorted([t[i],t[j]])))!='au'):continue
  A=[i for i,v in enumerate(t)if v=='a'];J=[j for j,v in enumerate(t)if v=='u']
  cs[len(A),t.count('c'),t.count('d'),tuple(sorted(sum(2**l for l,i in enumerate(A) if tuple(sorted([i,j])) in H) for j in J))]+=1
 assert cs=={(3,0,0,(0,1,3)):2,(2,1,0,(0,1,3)):2,(2,0,1,(0,1,3)):2,(2,2,0,(0,1)):1,(2,0,2,(0,1)):1,(2,0,0,(0,1,3,3)):1,(1,1,2,(0,1)):1,(1,2,1,(0,1)):1}
 assert sum(all(((i,j)in H)==(tuple(sorted((p[i],p[j]))) in H)for i,j in combinations(range(6),2))for p in permutations(range(6)))==2
 print('PASS exact column patterns and automorphisms')
def univariate():
 # Certificate of positivity on e in [1/8,1/2], in the basis of x^j(1-x)^(6-j)
 # substitute e=(1+4z)/(8+8z), z>=0. Check z=infinity too.
 x=Poly({(0,):1});A=7+4*x;E=1+4*x;S=A+E
 l=Q('0.07596419');K=Q(5,32);r=Q(27,125)
 F=l*(A+r*(S-6*E))*S**5+K*(-5*A**2*E**4+24*r*A*E**5-A**6)
 assert all(F[(0,)*i]>0 for i in range(7))
 # upper bound for (g(y)-g(b)-g'(b)(y-b))/(y-b)^2 using y<=1/8, b<=.074.
 # x^n divided difference of order 2 is sum_{k=0}^{n-2}(k+1)y^{n-2-k} b^k
 assert Q(15,16)*sum((k+1)*Q(1,8)**(3-k)*Q(74,1000)**k for k in range(4))<Q(1,100)
 print('PASS cut mass, g majorant')
qA,qB,qC,p=[Q(r,10**30)for r in [245752693193964558698730951179,305329998821230738239468275932,187654007570781085920453219855,550742619792644655308429171315]]
qT=qC*2;f0=1-qA-qT;e=f0-qB
u0=e+qB*(1-p)**3;d0=qB*p*(1-p)**2;l0=qB*p*p*(1-p)
lam=720*qA**3*(d0*l0+u0*d0-u0*l0)
cen=qB*p/f0
base=[qA,qT,u0,d0,d0,d0,l0,l0,l0,qB*p**3]
assert sum(base)==1 and Q(6,1000)<lam<Q(7,1000)
n=10;V=range(n)
vars=[Poly({(i,):1})for i in V]
loA,loT=Q('.215'),Q('.332')
rs=1-loA-loT
base[0]-=loA;base[1]-=loT
S=sum(vars)
orig=[rs*x for x in vars]
orig[0]+=loA*S;orig[1]+=loT*S
a,t,u,*_=orig;D=orig[3:6];L=orig[6:9];h=orig[-1];f=sum(orig[2:])
assert sum(orig)==S
X=[D[i]+sum(L)-L[i]+h for i in range(3)];Y=[v+h for v in L]
Z=f-2*sum(X)/(3*p)+sum(Y)/(3*p**2)
G=Q(15,16)*e**4*(e*(1-e)*S+(5-6*e)*(Z-e*S))*S**5+Q(1,100)*(Z-e*S)**2*S**4
J=h-2*p*sum(Y)/3+p*p*sum(X)/3
A=[(0,1,2,*[3+j for j in perm],*[6+j for j in perm],9)for perm in permutations(range(3))]
def check(eq):
 with gzip.open(Path(__file__).parent/('power%d.json.gz'%eq),'rt')as z:
  scale,ms,R,U=json.load(z)
 assert scale==10**13 and len(ms)==len(R)==219 and len(U)==4
 assert all(len(B)==10-eq for B in R) and all(len(B)==6-eq for B in U)
 for B in R:gram(B,scale//1000)
 for B in U:gram(B,0)
 with gzip.open(Path(__file__).resolve().parents[1]/'previous'/('power%d.json.gz'%eq),'rt')as old:
  assert U==json.load(old)[3]
 v=(Q('0.0759641926866361392144778992395056439153') if eq else Q('0.075963'))
 A1=30*eq*a*t**3*sum(x*(f-x)for x in X)
 A2=60*a**2*sum((u+D[i])*(sum(D)+sum(L)-D[i]-L[i])*(Y[i]**2+2*t*Y[i]+t**2*Q(2-eq,2)) for i in range(3))
 A3=120*a**3*u*sum(D[i]*L[j]for i,j in permutations(range(3),2))
 raw=v*S**6-A1-A2-A3-G-lam*J*S**5-Q(1,10)*S**4*((a-qA*S)**2+(t-qT*S)**2)-Q(28,100)*S**4*sum((x-qB*p*S)**2 for x in X)
 def feats(i,k):
  phi=[X[i]-cen*f,X[k]-cen*f,Y[3-i-k]-p*X[k],a-qA*S,t-qT*S]
  if not eq:phi.append(f)
  return phi
 for k in range(3):
  H=feats((k-1)%3,k);B=feats((k+1)%3,k)
  for M,r in zip(U,[X[k],f-X[k],t,a]):
   raw-=Q(10,3*scale)*a**3*r*sum(H[i]*M[i][j]*B[j]for i in range(len(H))for j in range(len(H)))
 # Expand fourth-moment Gram forms and symmetrize across all six permutations.
 C=Poly();covered=set()
 for idx,B in zip(ms,R):
  assert idx==sorted(idx) and len(idx)==4 and set(idx)<=set(V)
  assert tuple(idx) not in covered
  E=vars if not eq else [vars[j]-vars[2]*(base[j]/u0)for j in V if j!=2]
  J4=sum(E[i]*B[i][j]*E[j]for i in range(len(E))for j in range(len(E)))
  orb={tuple(sorted(pm[j]for j in idx))for pm in A}
  covered.update(orb)
  factor=Q(norm(idx)*len(orb),6*scale)
  for pm in A:
   for tail,x in J4.items():
    key=tuple(sorted(pm[j] for j in list(idx)+list(tail)))
    C[key]=C.get(key,0)+factor*x
 assert covered==set(combinations_with_replacement(V,4))
 P=raw-C
 assert set(P)==set(combinations_with_replacement(V,6)) and len(P)==5005
 m=max(abs(v)/norm(k)for k,v in P.items())
 print('eq',eq,'normalized residual',float(m),'blocks',len(R),len(U),flush=True)
 assert m<Q(1,10**8)
print('3 rows')
maps()
univariate()
for eq in range(2):check(eq)
print('PASS arbitrary AB')

