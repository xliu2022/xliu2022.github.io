from fractions import Fraction as Q
from math import comb
from itertools import product
if not __debug__: raise RuntimeError('Requires assertions')
class P(dict):
 def __add__(s,b):
    z=P(s)
    for k,u in conv(b).items():z[k]=z.get(k,0)+u
    return z
 __radd__=__add__
 def __mul__(s,b):
    z=P()
    for k,u in conv(b).items():
     for l,v in s.items():
      i=tuple(r+t for r,t in zip(k,l))
      z[i]=z.get(i,0)+u*v
    return z
 __rmul__=__mul__
 def __neg__(s):return s*(-1)
 def __sub__(s,b):return s+-conv(b)
 def __rsub__(s,b):return -s+b
 def __pow__(s,k):
    a=conv(1)
    for _ in range(k):a=a*s
    return a
def conv(x):return x if isinstance(x,P)else P({(0,0,0):Q(x)})
m,A,B=(P({tuple(int(i==j)for i in range(3)):Q(1)})for j in range(3))
m=Q('.342')+Q('.058')*m
Y=m*A
X=Y+(m-Y)*B*Q('.5')
p=Q('.55074262')

V=Y-Q('.09261191')-Q('1.10')*(X-Q('.16815824'))
R=Q('.02')*V**2+Q('.08')*(X-Q('.16815824'))**2+360*Q('.26')**2*Q('.0004')*((m-2*X+Y)*(X-Y)-Q('.0068'))-Q('1e-8')
assert all(max(t)<=3 for t in R)
idx=list(product(range(4),repeat=3))
def term(i,t):
    a=R[t]
    for j,k in zip(i,t):a*=Q(comb(j,k),comb(3,k))
    return a
S=10**15
def check(z,n):
    if min(z.values())>0:return 1
    assert n<40
    q=n%3
    def rep(i,r):return i[:q]+(r,)+i[q+1:]
    def half(a):
       return {i:sum(comb(i[q],k)*a[rep(i,k)]for k in range(i[q]+1))//2**i[q] for i in idx}
    def rev(a):return {i:a[rep(i,3-i[q])] for i in idx}
    return check(half(z),n+1)+check(half(rev(z)),n+1)
print('PASS Bernstein',check({i:int(sum(term(i,t)for t in R)*S//1) for i in idx},0))
from itertools import combinations
ranges=[]
for vertices in combinations(range(6),4):
 edges=list(combinations(vertices,2))
 bits=[1<<(j*(j-1)//2+i) for i,j in edges]
 ok={bits[i]+bits[j] for i,j in combinations(range(6),2) if set(edges[i])&set(edges[j])}
 ranges.append((sum(bits),ok))
assert max(sum((e&mask)in ok for mask,ok in ranges)for e in range(1<<15))==9
print('PASS 4-subsets')
q=Q
zero=q(0)
a,l,s,b,p0,k0=map(q,['.232','.26','.0028','.01','.1276','15.69'])
C=q('.52')
assert q('.3586')*(q('.3586')**2-q('.0519')**2)/4-q('.00086')*q('.394')>q('.0109')
assert q('.3572')**2/2>q('.0637')
assert 2/p0<k0 and p0<q('.134') and p0==a*q('.55')
assert (C/a)**2*4/27<q('.93')**2
assert q('.0067')/(a*b)*q('.551')**2/4<q('.22')
R=360*q('.0068')
D=108*k0*b**3
assert R*(q('.20')-s)>D+q('82.8')*(q('.77')-q('.20'))*b
def pos(x):return max(zero,x)
def slope(j):
 r=q(j,200); t=r+q(1,200)
 return C/(2*a)*t*(1-r)*(1+3*t)+q('.0067')/(a*b)*t*pos(q('.551')-r)-q('82.8')*b*a*r/2
slopes=[slope(j) for j in range(200)]
def verify(L,U,V,T,dep=0):
 u,v=L,V
 aa=max(a,L,V,L+V-h2)
 h0=max(h1,min(h2,pos(U+T+s-aa)))
 G=360*(q('.0109')+q('.0637')*pos(aa-U-T+h0-s))-180*q('.23')**2*h0
 def vm(u):return min(q('.157'),q('.00252')/u)if u else q('.157')
 d=vm(u)
 k=2/p0-u/p0**2 if u<=p0 else 1/u
 M=q('82.8')*(b*b+2*b*d+3*U*b+q('.0006')+d*d/4+s*(3*d+3*s))
 F=18*k*d**3+(90*k0+18*k)*b*(d*d+b*d+b*b)
 H=90*k*vm(v)**3
 z=min(U,T)/a
 r=max(h1/l,(L+V)/l-1)
 z=min(z,h2/a)
 e=max([zero]+slopes[int(200*r):int(200*z)+1])*a/aa
 if G-M-F-H>2*e:return 1
 assert dep<30,(float(u),float(v),float(G-M-F-H-e))
 if dep%2==0:return verify(L,(L+U)/2,V,T,dep+1)+verify((L+U)/2,U,V,T,dep+1)
 return verify(L,U,V,(V+T)/2,dep+1)+verify(L,U,(V+T)/2,T,dep+1)
n=0
for i in range(40):
 h1,h2=q(i,200),q(i+1,200)
 n+=verify(h1,q('.25'),h1,q('.25'))
print('PASS ordered edges',n)
def pay(L,U,V,T,dep=0):
 # a in [L,U], h/a in [V,T]
 dk=max(zero,q('.55')-T,V-q('.551'))
 gain=R*pos(L*V-s)+C*V*(1-T)**2/U+q('.0067')*dk**2/(b*U)
 if gain>D+q('82.8')*(q('.77')-L*V)*b:return 1
 assert dep<36,(float(U),float(T))
 if dep%3==1:return pay(L,(L+U)/2,V,T,dep+1)+pay((L+U)/2,U,V,T,dep+1)
 return pay(L,U,V,(V+T)/2,dep+1)+pay(L,U,(V+T)/2,T,dep+1)
print('PASS common mass',pay(a,l,zero,q(1)))
# If h >= .20, both endpoints are >= .20, no derivative estimates needed.
v=q('.00252')/q('.20')
k=1/q('.20')
M=q('82.8')*(b*b+2*b*v+3*q('.25')*b+q('.0006')+v*v/4+s*(3*v+3*s))
F=18*k*v**3+(90*k0+18*k)*b*(v*v+b*v+b*b)
assert 360*q('.0109')-180*q('.23')**2*q('.25')>M+F+90*k*v**3
print('PASS large overlap')
