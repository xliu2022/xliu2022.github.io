from fractions import Fraction as Q
from itertools import combinations,permutations
from collections import Counter
from math import prod
F={(0,1),(0,2),(0,4),(0,5),(1,3),(4,5)}
def adj(i,j):
 return i==j or (i//2-j//2)%5 in (1,4)
h=[114119290178,395072400312,83456453306,218049322611,189302533593]
m=[Q(x,10**12) for x in h]
x=[Q(x)for x in ['.11411929017788614010103885376374915882598663570578',
'.39507240031226174845617084962044253151237525895804',
'.08345645330591374588046133541155227701178937770516',
'.21804932261115469857164216998546508874232803386754']]
x.append(1-sum(x))
A=[(i,i,i,(i+2)%5,(i+3)%5,(i+k)%5)for i in range(5)for k in (1,4)]
def value(x):
 return 90*sum(prod(x[i]for i in p)for p in A)
def derive(x):
 H=[[0]*5 for _ in range(5)]
 g=[0]*5
 for p in A:
  z=90*prod(x[i]for i in p)
  for i in p:g[i]+=z/x[i]
  for i,j in combinations(p,2):
   v=z/(x[i]*x[j])
   H[i][j]+=v; H[j][i]+=v
 return g,H
def K(H,i,j):
 return H[i][j]-H[4][j]-H[i][4]+H[4][4]
if __name__=='__main__':
 aut=sum({tuple(sorted((p[i],p[j])))for i,j in F}==F for p in permutations(range(6)))
 assert aut==2
 M=Counter()
 def extend(p):
  if len(p)==6:
   M[tuple(sorted(p))]+=1;return
  for k in range(10):
   if all(adj(k,a)==((i,len(p))in F)for i,a in enumerate(p)):extend(p+[k])
 extend([])
 N=Counter()
 for i,i1,i2,j,k,l in A:
  for b in (0,1):
   for v in range(8):
    N[tuple(sorted([2*i+b,2*i+b,2*i+1-b,2*j+v%2,2*k+(v//2)%2,2*l+v//4]))]+=1
 assert M==N and len(N)==160
 print('160 terms verified, automorphism count',aut)
 assert sum(x)==sum(m)==1 and max(abs(a-b) for a,b in zip(x,m))<Q('5e-13')
 g,H=derive(x)
 gg=sum((u-g[4])**2 for u in g[:4])
 assert gg < Q('1e-96')
 d=Q('1e-6')
 U=derive([z+d for z in m])[1]
 L=derive([z-d for z in m])[1]
 # bound variation entrywise by U-L, then conjugate by e_i-e_4.
 B=[[U[i][j]-L[i][j] for j in range(5)]for i in range(5)]
 assert max(sum(B[i][j]+B[i][4]+B[4][j]+B[4][4]for j in range(4))for i in range(4))<Q('0.004')
 D=[[-K(H,i,j)-Q('0.024')*(i==j)for j in range(4)]for i in range(4)]
 for i in range(4):
  assert D[i][i]>0
  for j in range(i+1,4):
   for k in range(i+1,4):D[j][k]-=D[j][i]*D[i][k]/D[i][i]
 t=value(x)
 z=Q('.06553643321361593749569281236850873259395562594877222712036550217231196821394159')
 assert t>Q('.065536433213615') and z<t<t+25*gg<z+Q('1e-80')
 print('lower numerator',t.numerator,'denominator',t.denominator)
 print('box Hessian bound -0.020 and density floor 10^-80 verified')
 assert 180*Q('.08')**4>Q('.007')
