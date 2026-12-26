"""Generate path extensions with two specified wrong endpoints (0,j).
One or two more distinguished positions may be absent from all groups (*=8).
Cross adjacencies among the last positions are prescribed by C8.
"""
from forms import *
from functools import lru_cache
@lru_cache(None)
def profiles(j,kind):
 # kind B base, S one contact, X one external, SS two contacts, D disjoint error
 n={'B':2,'S':3,'X':3,'SS':4,'M':4,'D':4,'SX':4,'XX':4}[kind]
 out=defaultdict(set)
 for p in permutations(range(7),n):
  def link(a,b):return abs(a-b)==1
  if link(p[0],p[1])==adj(0,j,8):continue
  lab=p+tuple(i for i in range(7)if i not in p)
  flags=tuple(int(link(a,b))for a,b in combinations(p,2))
  def ext(g):
   m=len(g)
   if m==7:
    c=tuple(g[n:].count(i)for i in range(8))
    index=(2,)if kind=='X' else (0,1) if n<4 else ()
    d=tuple(tuple(sum(g[u]==i and link(lab[v],lab[u])for u in range(n,7))for i in range(8))for v in index)
    if index==(0,1):d=(d[0][0],d[1][j])
    if index==(2,):d=d[0]
    out[flags,g[2:n]].add((c,d))
    return
   if m<n and (kind=='X' or kind=='XX' or (kind=='SX' and m==3)):
    ext(g+(8,))
    return
   v=lab[m]
   for h in range(8):
    mask=tuple(b for b in range(m) if g[b]!=8 and g[b]!=h and link(v,lab[b])!=adj(g[b],h,8))
    if m<n and kind=='M':
     if m==3 and 2 not in mask:continue
    elif m<n and kind=='D':
     if mask!=(()if m==2 else (2,)):continue
    elif m<n:
     if not mask or mask[-1]>=2:continue
    elif mask:continue
    ext(g+(h,))
  ext((0,j))
 return dict(out)
if __name__=='__main__':
 for k in ['B','S','X','SS','D','SX','XX']:
  for j in range(1,5):
   w=profiles(j,k)
   print(k,j,len(w),sum(map(len,w.values())),max(sum(1/num(c)for c,d in v)for v in w.values()),flush=True)

