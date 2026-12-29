from scout import *
from math import factorial,isqrt
from fractions import Fraction as Q
C=[188876622]+[80845031]*4+[0]+[121935813]*4
C[0]+=2;assert sum(C)==10**9
def taylor(pol,order,drop=False):
    out=[Counter()for _ in range(order+1)]
    for m,w in pol.items():
        for j in range(order+1):
            for t in combinations(range(order),j):
                u=tuple(m[i] for i in t)
                out[j][u]+=w*prod(C[l] for i,l in enumerate(m)if i not in t)
    g=[out[1][i,] for i in ix]
    c=sum(g)//9
    e=sum((v-c)**2 for v in g)
    if not drop:e+=max(0,out[1][5,]-c)**2
    const=out[0][()]
    vals=[const,isqrt(e)+1]
    for j in range(2,order+1):
        vals.append(isqrt(sum(v*v*prod(factorial(s)for s in Counter(m).values())for m,v in out[j].items())//factorial(j))+1)
    b=out[2]; M=[[b[min(i,j),max(i,j)]*(1+(i==j)) for i in range(10)]for j in range(10)]
    G=[sum(r)for r in M];F=sum(v*v for r in M for v in r)-sum(i*i for i in G)//5+sum(G)**2//100+1
    vals[2]=isqrt(F)//2+1
    return [Q(v,10**(9*(order-j)))for j,v in enumerate(vals)]
def test(poly,r):
    return sum(v*r**i for i,v in enumerate(poly))
def rootpoly(rows,B):
   D=Counter()
   for p,v in rows.items():
      if all(B[i]==e for i,e in p):
          D[tuple(i for i,e in p)]+=60*v
   return D
def pairpoly(rows,i,j):
   D=Counter()
   for p,v in rows.items():
      for t,(m,q) in enumerate(p):
          if m!=j:continue
          T=p[:t]+p[t+1:]
          if all(adj(i,k)==e for k,e in T):
              D[tuple(k for k,e in T)]+=12*v*(1 if adj(i,j)==q else -1)
   return D
