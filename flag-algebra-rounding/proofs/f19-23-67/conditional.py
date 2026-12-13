"""Enumerate conditional flag distributions for each possible ordered root placement."""
from collections import Counter
from functools import lru_cache
import math
from counts import template, compositions

def conditional(k,block):
 t=block['t'];m=5 if k==19 else 4;A=template(k).tolist();n=(8-t)//2
 tails=[]
 for ss in compositions(n,m):
  tail=tuple(i for i,s in enumerate(ss) for _ in range(s));mult=math.factorial(n)//math.prod(math.factorial(s) for s in ss)
  tails.append((ss if k==19 else (sum(ss[:2]),sum(ss[2:])),tail,mult))
 flag=block['flag'];fixed=block['root'];data=[];seen=set()
 def gen(root):
  j=len(root)
  if j==t:
   yield root;return
  for side in range(m):
   if all(A[y][side]>1 or A[y][side]==(fixed>>(j*(j-1)//2+i)&1) for i,y in enumerate(root)):yield from gen(root+(side,))
 @lru_cache(None)
 def choices(az,bz):
  opts=[(0,0,0)]
  for e in az:opts+= [(ms+(1<<e),i+1,j) for ms,i,j in opts]
  for e in bz:opts+= [(ms+(1<<e),i,j+1) for ms,i,j in opts]
  return opts
 for root in gen(()):
  D=Counter()
  for ss,tail,mult in tails:
   col=root+tail;base=0;va=[];vb=[];i=0
   for r in range(t,t+n):
    for s in range(r):
     j=A[col[r]][col[s]]
     if j==1:base|=1<<i
     if j==2:va.append(i)
     if j==3:vb.append(i)
     i+=1
   for mask,aa,bb in choices(tuple(va),tuple(vb)):
    key=(ss,(aa,len(va)-aa,bb,len(vb)-bb),flag[base|mask])
    D[key]+=mult
  r=tuple(sorted(D.items()))
  if r not in seen:data.append(r);seen.add(r)
 return data
