"""Check the conditioned exclusions for five core samples and a free root."""
from prism import *
import sys
def generate():
 profiles=set()
 for t in combinations_with_replacement(range(10),5):
  c=tuple(t.count(i) for i in range(10))
  cells=[[v+1 for v,y in enumerate(t)if y==i]for i in range(10)]
  fixed=mask((i+1,j+1)for i,j in edges(5)if t[i]!=t[j])
  wanted=mask((i+1,j+1)for i,j in edges(5)if adj(t[i],t[j]))
  for b in P:
   if b&fixed!=wanted:continue
   d=tuple(sum(bool(b&bit(0,v))for v in I)for I in cells)
   profiles.add((c,d))
   for i,I in enumerate(cells):
    r=len(I)
    if r<2:continue
    if r==5:
     assert d[i]in(1,2);continue
    assert d[i]==1
    if r==2:
     assert bool(b&bit(*I))==(not any(adj(i,j)for j in t))
    else:
     u=next(v for v in I if b&bit(0,v))
     assert sum(bool(b&bit(u,v))for v in I if u!=v)==1
 assert len(profiles)==1140
 out=[]
 for c,d in sorted(profiles):
  if max(c)==5 and max(d)==2:continue
  tag=0
  denom=prod(factorial(k)*factorial(n-k)for n,k in zip(c,d))
  if max(c) in (3,4):denom*=2
  if max(c)==2 and c.count(2)==1:
   i=c.index(2)
   tag=1+2*i+int(not any(c[j] and adj(i,j)for j in range(10)))
  assert not 120%denom
  out.append((tag,120//denom,*c,*d))
 assert len(out)==1130
 return out
if __name__=='__main__':
 with Path(sys.argv[1]).open('w')as f:
  for x in generate():print(*x,file=f)
 print('PASS 1140 root profiles, 1130 positive terms, all repeated-label restrictions')
