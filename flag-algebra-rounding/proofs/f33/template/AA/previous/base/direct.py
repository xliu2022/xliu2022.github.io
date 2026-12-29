"""Direct enumeration of the 12-class construction over Q(sqrt(3)), without component formula."""
from itertools import permutations,combinations
n=10**30
a=245752693193964558698730951179
b=305329998821230738239468275932
c=187654007570781085920453219855
e=n-a-b-2*c
q=550742619792644655308429171315
w=[(a*24,0),(b*24,0),(c*24,0),(c*24,0)]+[(3*e,e)]*4+[(3*e,-e)]*4
assert tuple(map(sum,zip(*w)))==(24*n,0)
target={1,2,4,5,12,15}
def pair(i,j):
 if j<i:i,j=j,i
 if i==0:return [n,q,n,n][j]if j<4 else 0
 if i==2 and j==3:return n
 if i<4:return 0
 return n*int(i//4!=j//4 or (i^j)==1)
def search(t=(),u=1,v=0):
 i=len(t)
 if i==6:return u,v
 x=y=0
 for j,(r,s) in enumerate(w):
  m=1
  for h,z in enumerate(t):
   p=pair(j,z)
   m*=p if 10*h+i in target else n-p
   if not m:break
  if m:
   f,g=search(t+(j,),m*(u*r+3*v*s),m*(v*r+u*s))
   x+=f;y+=g
 return x,y
o={tuple(sorted(10*min(p[i],p[j])+max(p[i],p[j])for i,j in combinations(range(6),2)if i*10+j in target))for p in permutations(range(6))}
assert len(o)==360
u,v=search();assert v==0
den=(24*n)**6*n**15
L=u*len(o)*10**40//den
assert L==759641926866361392144778992395056439153 and u*len(o)*10**40%den
print('PASS direct integer lower bound',L,'times 10^(-40)')
