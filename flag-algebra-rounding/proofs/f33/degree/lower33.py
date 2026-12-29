"""Attained rational lower bound. Counts labelled F33 maps directly, no SDP."""
from fractions import Fraction as Q
from itertools import permutations
import math
if not __debug__:raise RuntimeError("enable assertions")
T=10**14
def graph(i,j):return tuple(sorted((i,j)))in ((0,1),(0,2),(0,4),(0,5),(1,2),(1,5))
def edge(i,j):
 if j<i:return edge(j,i)
 if i==0 and j==1:return 55074261979264
 if j<=3:return T*int((i,j)in ((0,0),(0,2),(0,3),(2,3)))
 if i<4:return 0
 return T*int(i//4!=j//4 or i!=j and i//2==j//2)
w=[24575269319396,30532999882123,18765400757078,18765400757078]
e=T-sum(w);u=21132486540519
m=[x*(4*T)for x in w]+[e*u]*4+[e*(T-u)]*4
assert sum(m)==4*T*T
def count(t=()):
 j=len(t)
 if j==6:return 1
 result=0
 for b,mass in enumerate(m):
  for i,a in enumerate(t):
   p=edge(a,b)
   mass*=p if graph(i,j)else T-p
   if mass==0:break
  if mass:result+=mass*count(t+(b,))
 return result
aut=sum(all(graph(i,j)==graph(p[i],p[j])for j in range(6)for i in range(j))for p in permutations(range(6)))
assert aut==2
density=Q(math.factorial(6)*count(),aut*sum(m)**6*T**15)
print('F33 automorphisms',aut,'density * 10^22 rounded down',density*10**22//1)
assert density>Q(7596419268663,T)
print('PASS')

