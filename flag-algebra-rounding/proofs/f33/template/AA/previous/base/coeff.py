from itertools import combinations,product,permutations
from collections import Counter
from fractions import Fraction as Q
import math
parts='abcde'
edges={1,2,4,5,12,15}
def coeff():
 z=Counter()
 for t in product(parts,repeat=6):
  e=f=0
  for i,j in combinations(range(6),2):
   x,y=sorted([t[i],t[j]])
   h=10*i+j in edges
   if x+y=='ab':e+=h;f+=not h
   elif h!=(x+y in ('aa','ac','ad','cd')):break
  else:
   z[''.join(sorted(t)),e,f]+=1
 return z
if __name__=='__main__':
 z=coeff();print(z)
 n=10**13
 w=dict(zip(parts,map(lambda a:Q(a,n),[2457470963976,3054443166733,1876755749336,1876755749336,734574370619])))
 assert sum(w.values())==1
 p=Q(5504725406201,n)
 v=360*sum(math.prod(w[c]for c in t)*p**e*(1-p)**f*r for (t,e,f),r in z.items())
 print(v,float(v));assert v>Q('0.075962325361404')
