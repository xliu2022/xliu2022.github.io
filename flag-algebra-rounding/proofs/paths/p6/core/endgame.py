"""Rational verification of the two necessary inequalities on an extremal core."""
from prism import *
import sys,math,json,weight
from functools import lru_cache
from math import floor

R=Q(6000000,99999)
p=Q(57,100)
alpha=Q(3,5)
eta=Q(9,5)
nu=Q(3601,100)
small=Q(9,20)
stop=Q(11,10)
lim=Q(3,2)
b,c,g=Q(23,400),Q(77,200),Q(153,5000)
stats=Counter()
# h=(L/Lambda)*10^-5, p >= Lambda - (Lambda/L)*h^4.
L=Q(480,11111)
hmax=Q(1,10**5)
xi=Q(1,10**6)
coarse=Q(2,1000)
def relax():
 h=hmax
 assert (1/L+15)/(6*(1-h*h)**5)+h*h/L<7
 assert 5*(1-2*h)**4>Q('4.9')
 assert (16+h/(30*L))/(1-2*h)**4<17
 assert h**4+14*L*h*h*Q('0.07')<Q(1,10**10)
 assert Q(10**6,720)*(2*h**4+6*14*L*h*h)<xi
 assert c+2*g<Q('.45')
 assert xi+Q(10**4,24)*L*h*(17*b+Q('.45')*10*7/Q('4.9'))<coarse and (1-b/c/10)**-6<2
 print('PASS perturbation bounds, count tolerance',xi,'coarse tolerance',coarse)
def costs():
 # Verify the implication to the same cost, by comparing three nonnegative terms.
 found=Counter()
 for path in sorted((here.parent/'exact/final').glob('*.json')):
  obj=json.loads(path.read_text())
  assert obj['price']==[1000]*5
  t,r,h=(obj[x]for x in ('th','rate','weight'))
  assert min(t,r,h)>0
  found[t,r,h]+=1
  assert Q(t,20000)*max(1,c*200000/r,g*1000000/h)<=b
 assert sum(found.values())==28
 print('PASS uniform cost',b,c,g,'from',sorted(found.items()))

def mass_gate():
 assert b/c<Q(4,25) and 2*b/g<4 and c>b/5
 assert nu>R*alpha and Q(901,100)>R*Q(15,100)
 assert Q(901,100)*b/c+alpha*nu*b<=nu*c
 assert 1-alpha*(b/c+b)-10*Q(3,10)**6>0
 # Check interval exclusions even with the 0.001 beta^2 rounding loss.
 lo=stop
 for k in (120,138,157,166,170,173,175,182):
  hi=Q(k,100)
  m=max(K-H for r,K,H in mass if r>=hi)
  assert (m+nu*g/2)*lo**2>nu*b+2*coarse
  lo=hi
 assert (Q(3,25)*(1-Q(4,90))+nu*g/2)*lo**2-Q(1,10**6)>nu*b+2*coarse
 assert max(K*lim**2+min(Q(0),nu*g/2-H)*stop**2 for r,K,H in mass if r>=stop)>nu*b+2*coarse
 print('PASS coarse gate, beta <',stop,'and rho <',lim,flush=True)

def readtables(work):
 global C,G,std,non
 C={a[0]:[Q(x,10**6)for x in a[1:]]for row in (work/'grid').read_text().splitlines()for a in [list(map(int,row.split()))]}
 assert set(C)=={0,*range(24,52)} and all(len(r)==73 and r==sorted(r,reverse=True)for r in C.values())
 G=C[0]
 std={};non={}
 for row in (work/'vtab').read_text().splitlines():
  word,s,*vals=row.split()
  j=int(s);a=list(map(int,vals))
  if word=='standard':
   assert len(a)==37 and j not in std
   std[j]=np.array([max(a[i:])for i in range(37)],dtype=object)
  else:
   assert word=='other'and len(a)==1 and j not in non
   non[j]=Q(a[0],1024*120*10**6*59049)
 assert set(std)==set(non)==set(range(19))
 assert all(non[j]<=non[j+1] and np.all(std[j]<=std[j+1])for j in range(18))

def chord(table,x):
 i=floor(x)
 if i==x:return table[i]
 return (i+1-x)*table[i]+(x-i)*table[i+1]

@lru_cache(None)
def bern(x):
 # 36 Bernoulli trials relaxed to arbitrary probabilities of total 8x.
 s=8*x;probs=[]
 for i in range(int(s)+1):
  for n in range(max(1,math.ceil(s)-i),37-i):
   t=(s-i)/n
   assert 0<=t<=1
   a=t.numerator;d=t.denominator
   row=[0]*i+[comb(n,k)*a**k*(d-a)**(n-k)for k in range(n+1)]+[0]*(36-n-i)
   assert sum(row)==d**n
   probs.append(row)
 u=np.array(probs,dtype=object)
 return u,u.sum(1)

@lru_cache(None)
def vertex(x,j):
 a,w=bern(x)
 return max(non[j],max(Q(z,k*120*1024*33*10**6) for z,k in zip(a@std[j],w)))

def bound_A(v,x):
 k=Q(floor(min(x,Q(1,2))*1000),1000)
 assert k>0 and 0<=v<=small
 j=floor(40*v)
 a=vertex(k,j)
 return a if 40*v==j else a+(40*v-j)*(vertex(k,j+1)-a)

def scale(l,h,x):
 return (l if x>=0 else h)*x

def core_loss(u,w0,w1,D,v):
 # V bounds D/w^2; t bounds d/w. The second moment uses the SAME upper cutoff.
 V=D/w0**2
 t=u/w0
 assert Q(24,100)<=t<Q(51,100)
 m=min(2*t,t+eta*V/t)
 A=1+p*v
 d=chord(G,40*v)
 j=floor(t*100);e=t*100-j
 r=(1-e)*chord(C[j],40*v)+e*chord(C[j+1],40*v)
 tail=A**2*(20*V/2+14*t*m/6)+A*(23*t**2*m/24+11*m*V/2)
 tail+=10*V**2/6+16*(V*t*m/6+t**3*m/120)+8*V*m**2/8
 K=d-max(0,d-r)*m/(2*t)-tail
 return scale(w0**4,w1**4,K)

def check(z0,z1,v0,v1,depth=0):
 assert 0<=z0<=z1<=b/c and 0<=v0<=v1<=lim
 stats['nodes']+=1
 stats['depth']=max(depth,stats['depth'])
 w0=1-z1/10;w1=1-z0/10
 D=b-c*z0
 u=c+g*p*w1*v1
 B=core_loss(u,w0,w1,D,v1)
 a=min(v1,stop)
 k=max(K-max(Q(0),H) for r,K,H in mass if r>=a)
 assert k>0
 P=w0**6*k*v0*v0
 F=R*(w0**6-1+alpha*z1)
 rhs=F-P+xi
 # First inequality: B D_actual <= rhs.
 if rhs-min(B,0)*D<0:
  stats['first']+=1;return
 if B<0 and v1>small:
  # Retain the mass term of the cost using D_actual <= D-g*w0^2*beta^2/2.
  credit=-B*g/2/w0**4
  dp=max(K*v0*v0+min(0,credit-H)*a**2 for r,K,H in mass if r>=a)
  if F-w0**6*dp-B*D+xi<0:
   stats['joint']+=1;return
 if v1<=small:
  m=min(2*u,u+eta*D/u)
  X=40+10*v1+43*v1**2
  S=25*(1+p*v1)**2
  J=w1**3*X+(w1**2*S/2+10*u/6)*m+5*D
  A=bound_A(v1,(c/w1-g*p*v1)/(1+p*v1))
  x=z1/10
  Zcoef=scale(w0**5,w1**5,alpha*R-A)-R/10*(20*x*x*w1**3+30*x**3*w1**2+18*x**4*w1+4*x**5)
  Dcoef=2*B-z1*J
  if min(Dcoef,Zcoef,2*w0**6*k)>=Q(1,4):
   print('last rectangle',z0,z1,v0,v1,'coeff minima',float(Dcoef),float(Zcoef),float(2*w0**6*k),flush=True)
   stats['origin']+=1;return
  constant=2*P+scale(z0,z1,Zcoef)
  lo=Q(0);hi=D
  if B>0:hi=min(D,rhs/B)
  if B<0:lo=max(lo,rhs/B)
  assert 0<=lo<=hi<=D
  if constant+scale(lo,hi,Dcoef)>xi:
   stats['second']+=1;return
 if depth>=32:raise ArithmeticError((z0,z1,v0,v1))
 if 3*(z1-z0)>v1-v0:
  s=(z1+z0)/2
  check(z0,s,v0,v1,depth+1);check(s,z1,v0,v1,depth+1)
 else:
  s=(v1+v0)/2
  check(z0,z1,v0,s,depth+1);check(z0,z1,s,v1,depth+1)

def tiny():
 # A local bound independent of extremality, also for integral rounding in finite graphs.
 # d <= .40, w >= .99999, v <= .02, D <= 10^-5, z <= 10^-5
 v=Q(1,50);w=Q(99999,100000);u=Q(2,5);d=Q(1,10**5)
 B=core_loss(u,w,1,d,v)
 V=bound_A(v,(c-g*p*v)/(1+p*v))
 J=40+10*v+43*v**2+(25*(1+p*v)**2/2+10*u/6)*(u+eta*d/u)+5*d
 print('tiny region: B =',float(B),'A =',float(V),'J =',float(J))
 k=max(K-max(Q(0),H) for r,K,H in mass if r>=v)
 assert B>1 and V<35 and J<60 and w**6*k>1
 assert alpha*R-Q('9.01')*d-35-60*d-Q(10000,48)*d>Q('0.5')
 assert g*w*w/2<=1 and c+g*p*v<u
 assert 4*xi<=d and 4*xi<=v*v
 print('PASS local deficit >= D + rho^2 + z/2 plus recursive deficits.')

def run():
 global mass
 relax()
 costs()
 readtables(Path(sys.argv[1]))
 mass=list(weight.run().values())
 mass_gate()
 check(Q(0),b/c,small,lim)
 check(Q(0),b/c,Q(0),small)
 leaves=sum(stats[k]for k in ('first','joint','second','origin'))
 assert stats['nodes']==2*leaves-2 and stats['origin']>0
 print('PASS exact rational cover',leaves,'terminal rectangles',dict(stats))
 print('Conclusion z + D + rho^2 <=',4*xi)
 tiny()
if __name__=='__main__':run()
