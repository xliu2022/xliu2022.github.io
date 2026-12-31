"""Small structural computations used after the six-pattern support is forced."""
from itertools import combinations,permutations
from fractions import Fraction as Q
from math import comb
if not __debug__:raise SystemExit('enable assertions')
def mul(s,t):
    a,b=s;c,d=t
    return (a*c+3*b*d,a*d+b*c)
def sub(s,t):return s[0]-t[0],s[1]-t[1]
eta=(-3,2); r=-Q(1,2),Q(1,2)
assert mul(eta,sub((1,0),mul(mul(r,r),r)))==mul((3,0),mul(r,mul(sub((1,0),r),sub((1,0),r))))
assert mul((Q(comb(6,3),64),0),mul(eta,eta))==(Q(105,16),-Q(60,16))
for p in permutations('123'):
    s=(0,0)
    for i in range(3):
        w=(1,0)
        for j in range(3):
            if i==j:continue
            if (j>i)!=(p[j]>p[i]):w=mul(w,(0,-int(i<j)))
        s=s[0]+w[0],s[1]+w[1]
    t=''.join(p)
    assert mul(eta,s)==sub(mul((3,0),sub(eta,(int(t=='231'),0))),(0,int(t in ['132','213'])))
for s in ['231564','231645']:
    assert [i for i in range(1,6)if max(s[:i])<min(s[i:])]==[3]
    assert any(y<x<z for x,y,z in combinations(s,3))
assert all(not(max('1324'[:i])<min('1324'[i:]) and all(not(x<z<y or y<x<z)for t in ('1324'[:i],'1324'[i:])for x,y,z in combinations(t,3))) for i in range(1,4))
print('PASS three-point square, recursion, target cuts, exact constant and obstruction 1324')
