from pathlib import Path
from itertools import permutations
from math import comb
def hit(i,j):return i==j or (i//2-j//2)%5 in (1,4)
base=[2,4,0,6,1,1]
E={(i,j) for j in range(6) for i in range(j) if hit(base[i],base[j])}
assert E=={(0,1),(0,2),(0,4),(0,5),(1,3),(4,5)}
codes={tuple(hit(i,j) for j in base):min(8,i) for i in range(10)}
assert len(codes)==9
def bit(i,j):
 a,b=sorted([i,j]);return b*(b-1)//2+a
lookup={sum(1<<bit(p[i],p[j]) for i,j in E):p for p in permutations(range(6))}
assert len(lookup)==360
def six(s):
 def edge(i,j):
    p=bit(i,j)
    return (ord(s[1+p//6])-63)>>(5-p%6)&1
 val=[0]*5
 for a in range(8):
    for b in range(a):
       v=[j for j in range(8) if j!=a and j!=b]
       k=sum(edge(v[i],v[j])<<bit(i,j) for j in range(6) for i in range(j))
       if k not in lookup:continue
       p=lookup[k]
       x,y=[codes.get(tuple(edge(h,v[j]) for j in p),-1) for h in (a,b)]
       val[0]+=2
       val[1]+=(x<0)+(y<0)
       val[2]+=2*int(min(x,y)>=0 and min(x,y)<8 and edge(a,b)!=hit(x,y))
       val[3]+=(x==8)+(y==8)
       val[4]+=2*int(x==y==8)
 return [3*k for k in val]
