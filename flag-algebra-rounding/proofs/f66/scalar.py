"""Rational arithmetic for all analytic estimates, independent of the SDP solver."""
from fractions import Fraction as F
from math import comb
from itertools import combinations
from collections import Counter
if not __debug__: raise RuntimeError("Verification needs Python assertions")
def R(s):return F(str(s))
B=F(174,625); C=R(.70); L=R(.1120645562)
assert (9*L/B+28)**2<1000
k=R(.078);z=R(.022); mu=R(.085); c=R(.845)
def polycheck(name,n,left,right,f,m=256):
    # Forward differences at n+1 equally spaced points -> power basis -> Bernstein.
    vals=[f(F(i,n)) for i in range(n+1)]
    a=[F(0)]*(n+1);p=[F(1)]
    for i in range(n+1):
        for j,x in enumerate(p):a[j]+=x*vals[0]
        p=[(n*x-i*y)/(i+1) for x,y in zip([F(0)]+p,p+[F(0)])]
        vals=[y-x for x,y in zip(vals,vals[1:])]
    assert all(sum(x*t**j for j,x in enumerate(a))==f(t) for t in [F(-1),F(3,7),F(2)])
    worst=F(10)
    for r in range(m):
        h=(right-left)/F(m);l=left+r*h
        b=[sum(a[j]*comb(j,i)*h**i*l**(j-i) for j in range(i,n+1)) for i in range(n+1)]
        for i in range(n+1):
            v=sum(b[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))
            worst=min(worst,v)
    assert worst>0,(name,worst)
    print(name,'positive lower bound',worst)
def w(q):return q*q*(q-R(.16))**2
def auxiliary():
    # A paw has degrees 1,2,2,3. Check the cap on six vertices.
    subsets=list(combinations(range(6),4));edges=list(combinations(range(6),2))
    ways=Counter()
    for v in subsets:
        m=sum(1<<i for i,(x,y) in enumerate(edges) if x in v and y in v)
        for g in range(64):
            d=[0]*4
            for j,(x,y) in enumerate(combinations(range(4),2)):
                if g>>j&1:d[x]+=1;d[y]+=1
            if sorted(d)!=[1,2,2,3]:continue
            p=sum(1<<edges.index((v[x],v[y])) for j,(x,y) in enumerate(combinations(range(4),2)) if g>>j&1)
            sub=32767^m
            while True:
                ways[p|sub]+=1
                if not sub:break
                sub=(sub-1)&~m
    assert max(ways.values())==9
    base=lambda d:6*d*d*(1-d)**2+4*d**3*(1-d)
    polycheck('root0',4,0,1,lambda d:C-base(d))
    polycheck('root1',4,0,1,lambda d:C-base(d)-R(.6)*(d**4-2*d*d*(1-d)**2-3*d**3*(1-d)))
    polycheck('mixed',3,0,1,lambda d:R(1.39)-6*d+8*d*d-3*d**3)
    polycheck('Q4',4,0,1,lambda x:R(.00243)+R(3.3)*w(x)-x**4)
    polycheck('Q2',4,0,R(.79),lambda x:R(.0565)+21*w(x)-(x+R(.0031))**2)
    polycheck('Q5',5,0,R(.79),lambda x:R(.00039)+R(1.3)*w(x)-(x+R(.0031))**5)
    # If t<1/(1+6c), charge at most 6 B Q_5 to the big block.
    polycheck('outer',7,R(.13),1/(1+6*c),lambda t:
       (1-t)*(L-6*B*(t*(1-t)**5+(1-t)*t**5))-
       6*B*R(.0017)*(1-(1+6*c)*t),m=64)
def check(lo,hi,rl,rh,sl,sh):
    # e0=rM and lost mass u=sN/w(a0-k), r+s<=1.
    if rl+sl>1:return {}
    dist=max(F(0),lo-R(.168),R(.168)-hi)
    M=R(.00024)-R(.35)*dist**2
    if M<0:return {}
    a0=1-lo
    N=M*(R(.832)-lo)**2/R(.12)
    e0=rh*M;u=sh*N/w(1-hi-k);v=e0/k
    t=hi+u;a=a0+v
    e=e0+k*u+(t-k)*v
    rem=N*(1-rl-sl)
    Q4=R(.00243)*a0+R(3.3)*N
    Q2=R(.0565)*a0+21*rem+v*(a-k)**2
    Q5=R(.00039)*a0+R(1.3)*rem+v*(a-k)**5
    def P(b):
        return 5*t*b*(6*a*a-8*a*b+3*b*b)+30*b*Q2+R(6.95)*t**3+30*e
    X=k+v
    H=(L-6*B*Q5-t**6-6*B*a*t**5-6*e*P(X))/(6*t)
    W=L-B*hi**5-5*C*(Q4+hi**4)-20*e0
    b0=Q5/(a0-k)**5
    def gain1(b):
        return (W-B*min((a0-k)**5,Q5/b))/hi-20*u*a0**3-10*b*a**3-P(b)
    def gain2(b):
        return (H-B*(a-b)**5)/b-P(b)
    return dict(min_deg=k-u-mu*a,Q5=R(.0017)-Q5,large=R(.2)-t,small=lo-v-R(.13),
        shift=R(.0031)-v,cap=R(.79)-(a-k),switch=z-b0,
        first=gain1(b0),second=gain1(z),third=gain2(z),fourth=gain2(X))
def boxes():
    assert R(.35)*R(.027)**2>R(.00024)
    worst={};count=0
    # At r+s=1 the closed cells include the shared corners.
    for j in range(282,390):
        for i in range(10):
            for l in range(10-i):
                b=check(F(j,2000),F(j+1,2000),F(i,10),F(i+1,10),F(l,10),F(l+1,10))
                if not b:continue
                assert min(b.values())>0,(j,i,l,b)
                count+=1
                for key,val in b.items():worst[key]=min(val,worst.get(key,val))
    assert count==5830
    print('accepted boxes',count)
    print('minima rounded DOWN in units of 10^-8',{k:v*10**8//1 for k,v in worst.items()})
if __name__=='__main__':
    auxiliary()
    boxes()
