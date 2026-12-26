
"""Constants, elementary word and recursive identities. No numerical tolerance."""
from fractions import Fraction as Q
from math import factorial as fac
if not __debug__:raise RuntimeError('enable assertions')
L=Q(9*fac(8),9**8-9)
assert L==Q(5040,597871)
C=Q(fac(9),9**9-9)
assert C==Q(126,134521)
u=1-(1-Q(1,9**8))/(1-Q(1,9**9))
assert u==Q(1,48427561) and L/C-9==Q(1,597871)
p1=10*C*u;p2=5*C*(1-u)
assert 299999*p1<2*p2==48427560*p1
assert Q('.943')**2>Q(8,9)
assert Q('.624')**2>Q(7,18)
assert Q('9.009')*28*9/(81*49)<Q('.573')
assert Q(9,2)**2/6==Q('3.375')
assert Q(9,3)**3/6==Q('4.5')
assert Q('.624')*Q('.54') < Q(7,16)*(1-Q('.60')/9)
assert Q('.4')/((1-Q('.4')*Q('.943'))*Q('1.2'))<1
assert sum(Q(1,fac(i))for i in range(5)) * Q('.37')>1
assert Q(9)/Q('9.18')==Q(50,51)
def legal(i):
 return [{(i-1)%9,(i+1)%9}|v for v in [set(),{i}]]
for opt in (0,1):
 s=legal(0)[opt]
 pairs=( [{8,3},{1,6}] if not opt else [{8,2},{1,7}])
 for t in range(512):
  word={j for j in range(9)if t>>j&1}
  if int(0 in word)!=opt:continue
  other=[i for i in range(1,9) if word in legal(i)]
  assert len(other)<=1
  if not other:continue
  diff=s^word;i=other[0]
  if min(i,9-i)<=2:assert any(d<=diff for d in pairs)
  else:
   core=set.intersection(*(s^z for z in legal(i)))
   assert len(core)>=4 and core<=diff
print('PASS constants.  L =',L,' c =',C,' g =',L/C-9,' p1/(10c) =',u)

