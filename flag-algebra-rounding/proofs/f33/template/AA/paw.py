"""Rational bounds for the induced paw in the AA missing graph."""
from roles import groups, canonical, C
from collections import Counter
from fractions import Fraction as Q
from math import comb
if not __debug__:raise RuntimeError
cnt=Counter(map(canonical,groups()))
seen=set();blocked={}
for (k,m,c,d,l),n in cnt.items():
 if len(m)<4:continue
 if k==4:
  assert m==((0,1),(0,2),(0,3),(1,2)) and n==1
  seen.add((c,d,l))
  continue
 if k==5:
  assert c==d==0
  tag={ (0,):(0,1,2,3), (8,):(0,1,2,3), (20,):(0,1,2,4), (29,):(0,2,3,4), (22,):(0,1,2,4) }[l]
 else:
  assert k==6 and n==1 and l==()
  tag=(0,1,2,5)
 assert [(i,j) for i,j in C(range(4),2) if (tag[i],tag[j])in m]==[(0,1),(0,2),(0,3),(1,2)]
 rest=set(range(k))-set(tag)
 if k==6:
  assert all((0,j) in m for j in rest)
  continue
 j=rest.pop()
 for r in range(n):
  assert r<=1
  new=tag if r==0 else (tag[0],tag[2],tag[1],tag[3])
  code=sum(2**i for i,t in enumerate(new)if tuple(sorted((t,j)))in m)
  assert code not in blocked
  blocked[code]=l
assert set(blocked)=={0,1,3,5,7,15}
assert seen=={(0,0,(0,15)),(0,0,(8,14)),(0,0,(10,10)),(1,0,(0,)),(0,1,(0,))}
print('PASS paw projections',blocked)
a,t,m=map(Q,('.251','.381','.39'))
assert max(t*m,m*m/2,(t+m)**2/4)<Q('.149')
C0,C1,Q0,L=map(Q,('.354','.091','.016','.31'))
assert 360*a**4*(Q('.149')+a*m)<C0 and 360*a**6<C1
assert Q('.00086')<Q('.24075')**2*Q0
A,B=Q('.0099')*3,Q('.0079')
assert Q0*(C0/L+C1)<3*Q('.0067')
# Low d. r = sqrt(tau). Check the cubic on [0,1] by rational intervals.
for j in range(1000):
 x,y=Q(j,1000),Q(j+1,1000)
 assert (C0*Q('.127')*y+C1*Q0)*(1-x*x) < A*(1-y*y)+B*x*x
assert Q('.127')**2>Q0
for g in [Q('.15'), Q('.395')]:
 b=Q('1.24');c=Q('.94')+g
 v=min(L,b/(2*c)) if g==Q('.15')else max(L,b/(2*c))
 q=Q('.30')-b*v+c*v*v-Q('.62')*Q0
 print('variance coefficient at minimum',q)
 assert q>Q('.002')
print('PASS mean defect bound')
