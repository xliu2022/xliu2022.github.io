from forms import *
def pairs(k,j):
 m=k-1
 pats=set()
 for i,h in combinations(range(m),2):
  if (h-i==1)==adj(0,j,k):continue
  for p,q in [(i,h),(h,i)]:
   pos=[p,q]+[a for a in range(m) if a!=p and a!=q]
   def rec(b):
    if len(b)==m:
     c=tuple(b[2:].count(a)for a in range(k))
     d=tuple(sum(abs(x-y)==1 and b[t]==v for t,y in enumerate(pos) if t>=2) for x,v in [(p,0),(q,j)])
     pats.add((c,d));return
    v=pos[len(b)]
    for a in range(k):
     if all(a==g or (abs(x-v)==1)==adj(a,g,k)for g,x in zip(b,pos)):rec(b+[a])
   rec([0,j])
 return sorted(pats)
def test(k,j,n=10):
 f=pairs(k,j)
 mx=0
 for a,b in product(range(n+1),repeat=2):
  s=0
  for c,(e,h) in f:
   t=Q(1,num(c))
   for u,d,x in [(c[0],e,a),(c[j],h,b)]:
    t*=Q(comb(x,d)*comb(n-x,u-d),comb(n,u))
   s+=t
  if s>mx:mx=s;w=a,b
 return len(f),mx,w
if __name__=='__main__':
 for k in range(8,11):
  for j in range(1,k//2+1): print(k,j,test(k,j))

