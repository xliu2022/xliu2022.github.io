"""Reconstruct every term that changes as W[M] varies.
Columns here are B union E. Since E is disconnected, copies with a
non-isolated vertex in E are wholly independent of W[M].
"""
from itertools import combinations as C, permutations as P, product
from collections import Counter
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Need assertions')
V=range(6)
E={(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)}
def edge(i,j,E=E):return int(tuple(sorted((i,j)))in E)
def auto(n,F):
 return sum(all(edge(p[i],p[j],F)==edge(i,j,F)for i,j in C(range(n),2))for p in P(range(n)))
def groups(free=False):
 for col in product(range(3),repeat=6):
  if any(edge(i,j)!=int((x,y)==(0,1))for i,j in C(V,2) for x,y in [sorted((col[i],col[j]))]if (x,y)not in [(0,0),(0,2),(1,1)]and not(free and x==y==2)):continue
  yield tuple(tuple(i for i in V if col[i]==k)for k in range(3))
def canonical(g):
 a,m,l=g
 return min((len(a),tuple((i,j)for i,j in C(range(len(a)),2)if not edge(p[i],p[j])),tuple(sorted(sum(edge(y,t)<<r for r,t in enumerate(p))for y in l)),len(m),tuple((i,j) for i,j in C(range(len(m)),2)if edge(q[i],q[j])))for p in P(a) for q in P(m))
def main():
 assert [g for g in groups(True)if len(g[1])>=2]==[g for g in groups()if len(g[1])>=2]
 keys=Counter(canonical(g)for g in groups()if len(g[1])>=2)
 H=((0,1),(0,2),(0,3),(0,4),(1,2),(1,3))
 assert auto(6,E)==2
 assert keys==Counter({(2,(),(0,1),2,()):1,(1,(),(0,1),3,H[:2]):1,(1,(),(0,),4,H[:2]):1,
                      (0,(),(0,),5,H):1,(0,(),(),6,H):1})
 from math import factorial as fact
 for a,holes,cols,n,F in sorted(keys,key=lambda k:k[3]):
  mult=Q(fact(6)*auto(n,F),auto(6,E)*fact(n))
  assert mult==[360,120,30,6,1][n-2]
  edits=min(sum((c[i]!=c[j])!=edge(i,j,F)for i,j in C(range(n),2))for c in product(range(2),repeat=n))
  assert edits==max(0,n-3)
  print('M size',n,'row count',a,'columns',cols,'multiplicity',mult,'min defect',edits)
 assert (Q('.40')-Q('.26575'))/Q('.3953')>Q('.335')
 assert (Q('.45')-Q('.22575'))/Q('.3553')<Q('.680')
 assert Q('.40')-Q('.26575')-Q('.0021')/Q('.17765')>Q('.12')
 assert Q('.05')+Q('.0021')/Q('.12')==Q('.0675')
 assert Q('.0021')+Q('.0675')**2/2<Q('.0065')
 assert all(Q(17,18)*Q(i)>=Q(j)for i,j in [('.720','.68'),('.550','.50'),('.105','.095')])
 assert Q(17,18)*Q('.78')+Q(1,18)*Q('1.50')==Q('.82')
 print('PASS roles, defects, degree window, interpolation')
if __name__=='__main__':main()
