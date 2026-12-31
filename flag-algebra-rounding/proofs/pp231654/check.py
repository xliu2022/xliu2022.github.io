"""Exact verification in Q[s]/(s^2-3), elementary symmetry and Bernstein conversion."""
import itertools,json,math
from pathlib import Path
from fractions import Fraction as Q
cert=json.loads(Path(__file__).with_name("certificate.json").read_text())
def add(x,y): return x[0]+y[0],x[1]+y[1]
def prod(x,y):
    a,b=x;c,d=y
    return a*c+3*b*d,a*d+b*c
def r(x):return (Q(x),Q(0))
def subtract(x,y):return add(x,prod(r(-1),y))
def power(x,n):
    z=r(1)
    for _ in range(n):z=prod(z,x)
    return z
eta=(-3,2);rho=(-Q(1,2),Q(1,2))
assert prod(eta,subtract(r(1),power(rho,3)))==prod(prod(r(3),rho),power(subtract(r(1),rho),2))
assert prod(eta,(0,Q(1,3)))==(2,-1)
assert Q(17,10)**2<3<Q(7,4)**2
for p in itertools.permutations('123'):
    pat=''.join(p)
    def w(i,j):
        if p[i]<p[j]:return r(1) if i<j else r(0)
        return (0,-1) if i<j else r(1)
    v=r(0)
    for i in range(3):v=add(v,prod(w(i,(i+1)%3),w(i,(i+2)%3)))
    assert v==tuple(cert['moments'][pat])
    assert subtract(eta,r(int(pat=='231')))==add(prod(prod(r(Q(1,3)),v),eta),(0,Q(int(pat in ('132','213')),3)))
p=cert['pattern'];assert p=='231654'
assert [i for i in range(1,6) if max(p[:i])<min(p[i:])]==[3]
for sign,key in ((1,'increasing'),(-1,'decreasing')):
    assert [[i,i+1] for i in range(5) if int(p[i+1])-int(p[i])==sign]==cert[key]
assert math.comb(6,3)==20 and Q(20,2**6)==Q(5,16)
def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out
C=Q(5,16);f=[0,0,0,20,-60,60,-20]
D=[C*(int(i==0)-int(i==6))-(1-C/6)*x for i,x in enumerate(f)]
assert mul(cert['F'],[Q(5,48),-Q(5,48)])==D
for k,key in enumerate(('left','right')):
    a=[Q(0)]*6
    for i,d in enumerate(cert['F']):
        for j in range(i+1):
            a[j]+=Q(d*math.comb(i,j)*k**(i-j),2**i)
    b=[sum(a[j]*Q(math.comb(i,j),math.comb(5,j)) for j in range(i+1)) for i in range(6)]
    assert min(b)>0 and b==list(map(Q,cert[key]))
print('PASS exact Q(sqrt(3)) identities, direct cuts, twins, sixth degree identity and positive Bernstein rows')
