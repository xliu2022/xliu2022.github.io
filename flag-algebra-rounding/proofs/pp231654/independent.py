"""Independent enumeration by inserting roots and comparing all order types. No generated tables needed."""
from fractions import Fraction as F
from itertools import permutations,combinations
from math import comb
def norm(p):return tuple(sorted(p).index(y)+1 for y in p)
target=(2,3,1,6,5,4)
# Contract an adjacent pair by inserting two points of adjacent ranks into a five-pattern.
saw=[0,0]
for p in permutations(range(1,6)):
    for k,y in enumerate(p):
        u=p[:k]+p[k+1:]
        ev=(norm(u[:3])==(2,3,1) and k>=3 and max(u[:3])<min(y,u[-1]) and (k==3)==(y>u[-1]))
        inc=k==0 and u[0]<y<u[3]<u[2]<u[1]
        for d in (0,1):
            new=norm(p[:k]+(y,F(y)+F(1-2*d,2))+p[k+1:])
            assert (new==target)==(ev if d else inc)
            saw[d]+=new==target
assert saw==[1,2]
# Highest and rightmost roles force a suffix pair. Removing either leaves the other rooted A.
for marks in combinations(range(6),2):
    i,j=marks
    if not (target[i]==6 or j==5 and target[i]>target[j]):continue
    assert i>=3 and j>=3
    for h in marks:
        w=next(k for k in range(3,6) if k not in marks)
        assert (w-h)*(target[w]-target[h])<0 and min(target[w],target[h])>max(target[:3])
# Verify the entire cubic-moment identity at the two conjugates simultaneously by polynomial divisibility.
for p in permutations(range(3)):
    out=[0,0,0]
    for i in range(3):
        j,k=set(range(3))-{i}
        if any(l<i and p[l]>p[i] for l in (j,k)):continue
        d=sum(l>i and p[l]<p[i] for l in (j,k))
        out[d]+=(-1)**d
    a,b,c=out
    # 3*(eta-h)=eta*(a+bs+cs^2)+s*(p132+p213)
    a+=3*c
    assert (-9-3*int(norm(p)==(2,3,1)),6)==(-3*a+6*b,2*a-3*b+int(norm(p) in ((1,3,2),(2,1,3))))
# Test seven distinct rational points on each side for a degree <= 6 identity.
for h,row in enumerate(((1200,1320,1470,755,115,F(175,2)),(F(175,2),60,645,2380,5400,7200))):
    row=list(map(F,row))
    assert min(row)>0
    for i in range(7):
        z=F(i,6);t=(z+h)/2
        D=F(5,16)*(1-t**6)-(1-F(5,96))*20*t**3*(1-t)**3
        assert D==F(5,48)*(1-t)*sum(comb(5,j)*z**j*(1-z)**(5-j)*v for j,v in enumerate(row))/400
print('PASS 1200 pair expansions, boundary roles, 6 rooted triples, 14 exact evaluations')
