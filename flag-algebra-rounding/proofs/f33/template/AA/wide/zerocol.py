"""Remove the upper bound on the mass e of the isolated side.
Only rational arithmetic determines acceptance.
"""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('assertions required')
def z(v):return Q(v)
def g(u):return Q(15,16)*u**5*(1-u)
assert abs(Q('0.30532999882123')*Q('0.55074261979264')-Q('.16815824'))<Q('.0000001')
t=Q('.074'); y=Q('.165')
D=Q(15,16)*(sum((j+1)*y**(3-j)*t**j for j in range(4))-sum((j+1)*y**(4-j)*t**j for j in range(5)))
assert D<Q('.01')
assert Q(15,16)*Q('.0736')**4*(5-6*t)>Q('.00012')
print('divided difference',D)
# First prove phi(d)>=.0002+1/(4+620d) over each interval.
for j in range(10000):
 lo,hi=Q(j,10000),Q(j+1,10000)
 gamma=Q('.10') if lo<Q('.31') else Q('.36')
 val=Q('.28')-Q('1.14')*hi+(Q('.86')+gamma)*lo**2-Q('1.08')*Q('.009')
 assert val>=Q('.0002')+1/(4+620*lo)
assert 3/(4+620*Q('.009'))>Q('.30')
print('PASS harmonic row penalty')
# For e in [0.165,0.419], s in [0,0.419-e] bound Z from below and g(e) from above.
M=Q('.419');p=Q('.55075');X=Q('.16815')
stack=[(y,M,Q(0),M-y,0)]
count=0;depth=0
while stack:
 e,f,s,x,j=stack.pop()
 count+=1;depth=max(depth,j)
 if s>M-e:continue
 b=M-e
 Z=e+(max(s/p-b,0)**2/b if b else Q(0))
 lhs=Q('.01')*(Z-t)**2+Q('.00012')*(Z-t)+Q('.30')*max(X-x,0)**2
 if lhs>g(f):continue
 assert j<64
 if j%2:
  m=(s+x)/2;stack.extend([(e,f,s,m,j+1),(e,f,m,x,j+1)])
 else:
  m=(e+f)/2;stack.extend([(e,m,s,x,j+1),(m,f,s,x,j+1)])
print('PASS no e constraint, boxes',count,'depth',depth)
