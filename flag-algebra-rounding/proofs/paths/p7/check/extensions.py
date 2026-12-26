"""All ten-vertex graphs containing an 8-cycle, by orbiting its two spare points."""
from itertools import combinations
from collections import Counter
if not __debug__:raise RuntimeError('enable assertions')
def cycle(N):
 return all(len(r)==2 for r in N)
V=set(range(10))
def code(N):
 words=[];z=d=0
 for i,j in combinations(range(10),2):
  core=V-{i,j}
  H={a:N[a]&core for a in core}
  if not cycle(H.values()):continue
  p=[min(core)]
  p.append(min(H[p[-1]]))
  while True:
   t,=H[p[-1]]-{p[-2]}
   if t==p[0]:break
   p.append(t)
  if len(p)!=8:continue
  def label(x):
   return next((v for v in p if (N[x]&core)-{v}==H[v]),-1)
  a,b=label(i),label(j)
  z+=int(a<0)+int(b<0)
  if min(a,b)>=0 and a!=b and (a in N[b])!=(i in N[j]):d+=1
  u=sum((v in N[i])<<k for k,v in enumerate(p))
  v=sum((x in N[j])<<k for k,x in enumerate(p))
  words.append((canon(u,v),i in N[j]))
 return min(words),(len(words),z,d)
move=[[sum((u>>k&1)<<((r+s*k)%8)for k in range(8))for s in (1,-1)for r in range(8)]for u in range(256)]
def canon(u,v):
 return min((min(x,y),max(x,y))for x,y in zip(move[u],move[v]))
roots={canon(u,v)for u in range(256)for v in range(u+1)}
tot={}
for m,n in roots:
 for b in (0,1):
  N=[{(i-1)%8,(i+1)%8} for i in range(8)]+[set(),set()]
  for i,w in enumerate([m,n],8):
   for j in range(8):
    if w>>j&1:N[i].add(j);N[j].add(i)
  if b:N[8].add(9);N[9].add(8)
  k,r=code(N)
  assert tot.setdefault(k,r)==r
print('rooted',2*len(roots),'unrooted',len(tot),'by (cycles, unclassified, wrong)',Counter(tot.values()))
assert Counter(tot.values())=={(1,2,0):4003,(2,4,0):26,(2,2,0):394,(3,2,1):12,(3,0,0):4,(3,6,0):1,(4,0,0):12}
