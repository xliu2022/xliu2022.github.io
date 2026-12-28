"""Exact auxiliary checks for stability and eventual finite extremizers."""
from prism import *
A=Q(2,33333)
L=720*A
B=[(),(0,),(0,7),(0,1,8),(0,1,7,8),(0,1,2,8,9),
   (0,1,2,5,8,9),(0,1,2,3,5,8,9),(0,1,2,3,5,6,8,9),
   (0,1,2,3,4,5,6,7,8)]
K=(0,9,11,10,10,10,10,10,11,9)
def E(a):return sum(prod(a[i]for i in h)for h in H)
def orbit(T):
 return {tuple(sorted((i//5^j)*5+(i*k+l)%5 for i in T))for j in [0,1]for k in [-1,1]for l in range(5)}
@lru_cache(None)
def balanced(n):
 if n<6:return 0
 m,r=divmod(n,10)
 d=[m+int(i in B[r])for i in range(10)]
 return E(d)+sum(balanced(u)for u in d)
def lattice(s,w,n):
 # remaining n entries have sum s and sum of squares <= w
 if n==0:
  if not s and w>=0:yield ()
  return
 if s*s>n*w:return
 for v in range(-2,4):
  for t in lattice(s-v,w-v*v,n-1):yield (v,)+t
def run():
 for i,j in edges(10):
  assert sum(adj(t,i)!=adj(t,j)for t in range(10)if t!=i and t!=j)>=2
 for k in range(2,10):
  for t in combinations(range(10),k):
   assert any(0<sum(adj(i,j) for j in t)<k for i in range(10)if i not in t)
 print('PASS prism prime, distinct rows differ in >= 2 other places.')
 # stability summation and transfer
 assert 2*(2+Q(283,100)/(1-Q(354,1000)))<13
 assert Q(283,100)**2>8 and Q(354,1000)**2>Q(1,8)
 assert 3*(1+Q(200,9))*130000<10**7
 # Metric upper bound by absolute row sum of -50/209 n_ij.
 N=[(i,j,sum(i in t and j in t for t in H))for i,j in edges(10)]
 assert all(sum(n for i,j,n in N if v in (i,j))==180 for v in range(10))
 assert Q(50,209)*180<7**2
 assert all(A*n**6-balanced(n)<=Q(n**4,500)for n in range(1,100))
 total=0
 for r,T in enumerate(B):
  assert len(T)==r
  opt=orbit(T)
  d=[Q(int(i in T))-Q(r,10)for i in range(10)]
  def coeff(k):
   return -sum(prod(d[i]for i in u)for h in H for u in combinations(h,k))-A*comb(6,k)*sum(v**k for v in d)
  assert coeff(1)==0 and coeff(2)==K[r]-15*A*sum(v*v for v in d)
  assert abs(coeff(3))<=5 and abs(coeff(4))<=3 and abs(coeff(5))<=2 and abs(coeff(6))<=1
  low=10**9;seen=set();count=0
  for a in lattice(r,(599+10*r*r)//100,10):
   count+=1
   # d=a-r/10. The part of the quadratic term excluding the recursion.
   v=9*r*r-sum(n*a[i]*a[j]for i,j,n in N)
   assert sum((10*x-r)**2 for x in a)<600
   S=tuple(i for i,t in enumerate(a)if t==1)
   if set(a)<={0,1} and S in opt:
    assert v==K[r];seen.add(S)
   else:low=min(low,v)
  assert seen==opt and low>=K[r]+3,(r,seen,opt,low)
  total+=count
  print('residue',r,'checked',count,'quadratic',K[r],'orbit size',len(opt),'next >=',low,'cross counts',[sum(comb(len(set(h)&set(T)),j)for h in H)for j in range(7)])
 assert 11+sum(Q(a,10**k)for k,a in enumerate((5,3,2,1),1))+10*Q(11,10)**4/500<Q(10**4,800)
 assert 720*Q(1,800)<1
 n=10**10
 assert Q(10,n)>Q(2500,n**2)
 assert Q(26250,n**2)<Q(1,10**5) and Q(36*7,n)<Q(1,50)
 assert Q(77,200)+Q(153,5000)*Q(36,n)+Q(2500,n**2)<Q(2,5)
 assert Q(1250,1)<Q(355,10)**2 and Q(355,10)+Q(2500,n)<36
 assert Q(9,10)-Q(36,n)>Q(4,5)
 assert (60+10*A)*sum(Q(comb(6,j)*4**j,10**(9*(j-2)))for j in range(3,7))<Q(1,1000)
 assert (Q(209,100)-15*A)*6>Q(25,2)
 assert 15*A*6<Q(1,100)
 print('PASS finite bounds, all',total,'integer deviation vectors and n >=',n)
if __name__=='__main__':run()
