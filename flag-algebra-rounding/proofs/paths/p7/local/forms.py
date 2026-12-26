from itertools import *
from math import *
from collections import Counter,defaultdict
from fractions import Fraction as Q
def adj(i,j,k):return (i-j)%k in (1,k-1)
def legal(h,b,k):
 return (1<<((h-1)%k))|(1<<((h+1)%k))|(b<<h)
def vectors(k):
 # Assign the path minus a root, left to right, retaining every feasible cross pair.
 m=k-1
 pats=set()
 for root in range((m+1)//2):
  roles=[v for v in range(m) if v!=root]
  def extend(a):
   if len(a)==len(roles):
    c=tuple(a.count(i) for i in range(k))
    d=tuple(sum(u==i and abs(v-root)==1 for u,v in zip(a,roles)) for i in range(k))
    pats.add((c,d))
    return
   v=roles[len(a)]
   for i in range(k):
    if all(j==i or adj(i,j,k)==(v-w==1) for j,w in zip(a,roles)):
      extend(a+[i])
  extend([])
 return sorted(pats)
def num(v):return prod(factorial(i)for i in v)
def coeff(c,d):return Q(1,num(d)*num(x-y for x,y in zip(c,d)))
def typebits(k):return {legal(h,b,k):h for h in range(k) for b in (0,1)}
