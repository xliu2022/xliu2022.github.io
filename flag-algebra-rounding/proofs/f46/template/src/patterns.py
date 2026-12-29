from itertools import combinations as C,permutations as P
G=[(0,1),(0,2),(0,3),(1,3),(1,5),(4,5)]
E=list(C(range(6),2))
def mask(p):
 return sum(1<<E.index(tuple(sorted((p[i],p[j])))) for i,j in G)
def edge(g,i,j):
 return (g>>E.index(tuple(sorted((i,j)))))&1
A=sorted({mask(p) for p in P(range(6))})
def parts(m,n=5):
 if n==0:yield ();return
 for i in range(min(n,m),0,-1):
  for z in parts(i,n-i):yield (i,)+z
