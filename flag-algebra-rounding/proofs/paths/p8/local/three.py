from itertools import *
from collections import *
from math import *
def gen(m,f):
 stack=[]
 def rec(w):
  if len(w)==m:yield tuple(w);return
  for i in range(9 if w else 1):
   if all(f(i,j) or ((i-j)%9 in [1,8])==(k==len(w)-1)for k,j in enumerate(w)):
    yield from rec(w+[i])
 yield from rec([])
