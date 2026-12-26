"""Role words, single switches and rational constants."""
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
from math import factorial
if not __debug__:raise RuntimeError()
def roles(i):return {(i-1)%8,(i+1)%8}
valid={frozenset(roles(i)|({i} if b else set())):i for i in range(8)for b in range(2)}
assert len(valid)==16
for i,j in combinations(range(8),2):assert len((roles(i)^roles(j))-{i,j})>=2
for word,i in valid.items():
 for t in set(range(8))-{i}:assert word^{t}not in valid
u=Counter()
for j in range(256):
 a=frozenset(i for i in range(8)if j>>i&1)
 if a not in valid:u[sum(a^{i}in valid for i in range(8))]+=1
 if a in valid and valid[a]:
  e=(roles(0)^a)-{0}
  if valid[a]in (1,2,6,7):
   x,y=({7,2},{1,6}) if 0 in a else ({7,3},{1,5})
   assert x<=e or y<=e
  else:assert len(e)>=4
print('reversible',u)
assert max(u)==2
# The rational recurrence of the proposed construction, and the two cycle bounds.
L=Q(factorial(7),8**6-1)
c=Q(factorial(8),8**8-8)
assert L==8*Q(factorial(7),8**7)+L/8**6
assert c==Q(factorial(8),8**8)+c/8**7
assert 0<L/c-8<Q('.173')
assert 8*c<L and 8**8*c/factorial(8)>Q(8000,8173)

assert Q('.613')**2>Q(3,8)and Q('.936')**2>Q(7,8)
assert Q(8,36)*21*Q('8.064')/64==Q('.588')
assert Q(7*8**6,8**6-1)>7 and Q(factorial(7),8**6-1)==Q(80,4161)
assert Q('8.064')*84/64<Q('10.59')
assert Q('7.0')*Q('.613')*Q('.54')<3*(1-Q('.60')/8)
assert sum(Q(1,factorial(i))for i in range(6))>1/Q('.37')
print('PASS role separation and constants')
