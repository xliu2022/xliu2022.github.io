from effect import *
from math import prod
def costs(tag):
 S='AZDNQR'
 code={'A':3,'Z':2,'D':3,'N':1,'Q':1,'R':0}
 def group(u):
  return 'A' if u in 'AZ' else ('M' if u in 'DN' else 'L')
 for g in product(S,repeat=4):
  if tag=='x':
   if group(g[0])!='M':continue
   err=(0,2)
  elif tag=='y':
   if group(g[0])!='A':continue
   err=(1,2)
  else:
   if ''.join(group(c)for c in g[:2])!=tag:continue
   err=(2,3)
  def edge(i,j):
   if j==1:return 0
   if i<2:return code[g[j-2]]>>i&1
   a,b=(group(c)for c in(g[i-2],g[j-2]))
   return 2 if a==b=='A' else P(a,b)
  z=ids(lambda i,j:edge(i,j)==1)
  rest=[(i,j)for i,j in combinations(range(2,6),2)if edge(i,j)==2]
  vals=[]
  for state in product([0,1],repeat=len(rest)):
   k=z+sum(1<<(j*(j-1)//2+i) for (i,j),v in zip(rest,state)if v)
   p,q=err
   if tag!='MM':assert k>>(q*(q-1)//2+p)&1
   vals.append(gain(k)-gain(k^(1<<(q*(q-1)//2+p))))
  if max(vals)>0:
   yield g,max(vals)
def grouped():
 out={}
 for tag in ('x','y','AM','MM'):
  group=out[tag]={}
  for g,r in costs(tag):
    n=len(tag)
    group.setdefault(''.join(g[:n]),Counter())[''.join(sorted(g[n:]))]+=r
 return out
