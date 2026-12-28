"""One unassigned point and 1, 2 or 3 incident-to-core errors among the five other points."""
from prism import *
import sys
pairreps=(1,2,5,6,7)
def forms(g):
 # The last root is blank. Among the nonblank roots a star of missing/excess edges is fixed.
 n=len(g);assert n in (3,4)and g[0]==0 and g[-1]==10 and min(g[1:-1])>0
 ans=defaultdict(set)
 for t in combinations_with_replacement(range(10),6-n):
  a=g+t
  wrong=mask((0,i)for i in range(1,n-1))
  cross=mask((i,j)for i,j in edges(6)if j>=n and a[i]!=a[j] and a[i]!=10)
  need=mask((i,j)for i,j in edges(6)if ((cross|wrong)&bit(i,j)) and adj(a[i],a[j]))^wrong
  for b in P:
   if b&(cross|wrong)!=need:continue
   v=tuple(sorted((a[i],(b>>(i*(i-1)//2))&((1<<n)-1)) for i in range(n,6)))
   ans[b&((1<<(n*(n-1)//2))-1)].add(v)
 return ans
def maxstar(g,L):
 r=len(g)
 free=[(i,j)for i in range(10)for j,t in enumerate(g) if t in (10,i)]
 assert len(free)==13
 x=np.arange(1<<13);count=np.zeros(shape=x.shape,dtype=int)
 repeated=set()
 for pair in L:
  (a,u),(b,v)=pair
  if a==b:repeated.add(a);continue
  code=dict(pair)
  m=sum(1<<q for q,(i,j)in enumerate(free)if i in code)
  h=sum(((code[i]>>j)&1)<<q for q,(i,j)in enumerate(free)if i in code)
  count+=(x&m)==h
 return Q(int(max(count)))+Q(len(repeated),2)
def run():
 M=0;n=0;items=[]
 for j in pairreps:
  for k in range(1,10):
   g=(0,j,k,10)
   for h,r in forms(g).items():
    div=3 if j!=k and bool(h&4)!=adj(j,k)else 1
    a=maxstar(g,r)/div;n+=1
    if a>M:M=a;w=(g,h)
  g=(0,j,10)
  for h,r in sorted(forms(g).items()):
   items.append((j,h,sorted(r)))
 print('one blank with a two-edge star or triangle, upper',M,'at',w,'checked',n,flush=True)
 assert M==Q(49,2) and n==313
 assert len(items)==17 and sum(len(r) for _,_,r in items)==1076
 dest=Path(sys.argv[1])
 with dest.open('w')as out:
  print(len(items),file=out)
  for j,h,r in items:
   print(j,h,len(r),file=out)
   for line in r:print(*(c for p in line for c in p),file=out)
 print('one blank with a single error',len(items),'types and',sum(len(r)for j,h,r in items),'signatures')
if __name__=='__main__':run()
