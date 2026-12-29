from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
import sys
t0=Q('1.5082660237873612093154174556173516264058')
def f(t):return 6*t**7-18*t**6+14*t**5+47*t**4-150*t**3+184*t**2-126*t+39
assert f(t0)*f(t0+Q('1e-40'))<0
def vec(t):
 a=-(16*t**3-26*t**2+26)/(2*t**5-86*t**4+48*t**3+119*t**2-122*t-91)
 b=t*a;c=1-4*a-4*b
 return [c]+4*[a]+[Q(0)]+4*[b]
def grid(n):
 a,b=[round(vec(t0)[i]*n)for i in [1,6]]
 return [n-4*a-4*b]+[a]*4+[0]+[b]*4
def probs(n):
 x=grid(n)
 def adj(i,j):return i!=j and (i//5==j//5 or i%5==j%5)
 p=[0]*4
 for i,j,k in product(range(10),repeat=3):p[adj(i,j)+adj(i,k)+adj(j,k)]+=x[i]*x[j]*x[k]
 return [Q(sum(i*z for i,z in enumerate(p)),3*n**3),Q(p[2],n**3),Q(p[3],n**3)]
