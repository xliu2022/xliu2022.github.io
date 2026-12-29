"""Exact 3-dimensional interval subdivision for two middle vertices of the same colour."""
from fractions import Fraction as Q
from math import ceil, isqrt
from itertools import combinations, permutations
if not __debug__:raise RuntimeError
def qs(x):return list(map(Q,x.split()))
edges=['01','02','04','05','12','15']
def adj(i,j):return ''.join(map(str,sorted([i,j]))) in edges
def table():
 aut=[p for p in permutations(range(6)) if all(adj(i,j)==adj(p[i],p[j]) for i,j in combinations(range(6),2))]
 assert len(aut)==2 and aut[1]==(0,1,5,3,4,2)
 for i,j,rest,pattern,bits in [(0,1,[2,3,4,5],'VUXV',''),(0,2,[1,3,4,5],'VUXX','03'),(0,4,[1,2,3,5],'XXUX','0103'),(1,2,[0,3,4,5],'VUUX','0203'),(2,5,[0,1,3,4],'VVUU','0103')]:
  assert ''.join('UXYV'[adj(i,k)+2*adj(j,k)] for k in rest)==pattern
  assert ''.join(str(a)+str(b)for a,b in combinations(range(4),2)if adj(rest[a],rest[b]))==bits
 assert len(edges)==6
 print('PASS pair roles, automorphisms, residual edges')
table()
A,C,W,X,m=qs('.24575 .18765 .0002 .16816 .0064')
delta=Q('.00086')
one=Q(1)
def sqrtup(q):
 return Q(isqrt(q.numerator*10**20//q.denominator)+1,10**10)
def dist(lo,hi,x):return max(lo-x,x-hi,0)**2
def up(q):return Q(ceil(10**9*q),10**9)
cnt=0;leaves=0;worst=1;depth=0;maxr=0
def box(I,k=0):
 global cnt,leaves,worst,depth,maxr
 cnt+=1
 (a,A1),(c,C1),(d,D1)=I
 if c+d>Q('.39371') or C1+D1<Q('.35689'):return
 E=delta-dist(a,A1,A)-dist(c,C1,C)-dist(d,D1,C)
 if E<0:return
 h=min(c,d)
 # P(R, 4 sees all anchors, 01 edge, x sees 0,1 equally) from Mg.
 coef=Q('.00004736')/(6*c*d*h*a)
 val=one-E/h**2-(m+E/h)/a
 r=Q('.0172')
 for _ in range(9):
  assert val>5*r/(2*h)
  nr=up(coef/(val-5*r/(2*h)))
  if nr>=r:break
  r=nr
 if a+d-m-r>Q('.45') or A1+D1+m+r<Q('.415'):return
 if a+c-m-r>Q('.45') or A1+C1+m+r<Q('.415'):return
 l=max(Q('.34304'),1-A1-C1-D1);L=min(Q('.41486'),1-a-c-d)
 if L<l:return
 D=2*(m+r)
 # v<=.45-disagreement/2 and v<=a+d+r+m.
 v=min(Q('.45')-D/2,A1+D1+D/2)
 loss=D*(v*Q('.585')**2/4+m*Q('.585')*Q('.45')/2+Q('.585')*D**2/2)
 err=sqrtup(W*A1)
 G=(a-Q('.004'))*X*(l-X)-err*(max(abs(l-2*X),abs(L-2*X))+2*m)-W
 gain=(d-2*r)*(G-2*m*Q('.23')*A1-Q('.00015'))-E*L*A1/2
 assert d>2*r
 if gain-loss>Q('.000005') and r<Q('.009'):
  leaves+=1
  worst=min(gain-loss,worst);depth=max(depth,k);maxr=max(maxr,r)
  return
 if k>=42:raise ValueError(I,float(gain),float(loss),float(r))
 i=max(range(3),key=lambda i:I[i][1]-I[i][0])
 x,y=I[i];mid=(x+y)/2
 for q in [[x,mid],[mid,y]]:
  box(I[:i]+[q]+I[i+1:],k+1)
box([qs('.22825 .26325'),qs('.153 .223'),qs('.153 .223')])
print('PASS boxes',cnt,'surviving leaves',leaves,'depth',depth,'r <=',maxr,'min net /24 > 5e-6')
