"""Check the imbalance polynomial and three scalar inequalities after rect5.cpp."""
from fractions import Fraction as Q
import sys
def supports():
    # W has three ordinary row labels and seven special ones.
    # A column may also have an unused special label.
    possible=set()
    def rec(vals,k,l):
        if len(vals)<5:
            for x in range(min(k+1,3)):
                rec(vals+[x],max(k,x+1),l)
            for x in range(l+1):
                rec(vals+[3+x],k,max(l,x+1))
            return
        s=0
        for col in range(3+l+1):
            mask=sum(int((col==v)==(v>=3 and col>=3))<<i for i,v in enumerate(vals))
            s|=1<<mask
        possible.add(s)
    rec([],0,0)
    return possible
def run(fn,hs):
    data=open(fn)
    S,m,n=map(int,next(data).split()); assert S==2**42 and m==9 and n==5624
    X=[list(map(int,next(data).split()))for i in range(m)]
    assert X==[[17000,0,65000000,0,30000000,1000000],[0,10000000,0,0,0,0],[19000,0,65000000,0,30000000,1000000]]+[[0]*6]*6
    with open(hs) as a:
        assert [S,m,n,438]==list(map(int,next(a).split()))
        H=list(map(int,next(a).split()))
    T=[list(map(int,z.split())) for z in data]
    assert len(T)==len(H)==n and all(len(x)==8+m for x in T)
    supp=supports()
    def supported(mask):
        a=0
        for j in range(5):
            a|=1<<sum((mask>>(i*5+j)&1)<<i for i in range(5))
        return any((a&t)==a for t in supp)
    good=[supported(x) for x in H]
    assert sum(good)==672
    U=Q('.06592379095')
    scalar=[Q(0)]*3
    V=[Q('.065923744350159'),Q('.065923839860414'),Q('.065923739')]
    for i,x in enumerate(T):
        j=x[0];assert 0<=j<n and T[j][0]==i and good[i]==good[j]
        f,d,d2,h,e,jt,o,*_= [Q(x[t]+T[j][t],28800) for t in range(1,len(x))]
        f*=Q(15,32)
        orient=Q(15,64)*Q(T[j][1]-x[1],14400)
        var=d2-2*Q('.24')*d+Q('.24')**2
        def symmetric(k):
            return Q(x[8+k]+T[j][8+k],28800*S**2)
        def skew(k):
            return Q(x[8+k]-T[j][8+k],28800*S**2)
        for k in range(3):
            a,b,c,unused,u,w=[Q(h0,10**9) for h0 in X[k]]
            score=f+symmetric(k)-a*h+b*var+c*e+u*o+w*(jt-h/4)
            scalar[k]=max(scalar[k],score)
        A=f+symmetric(3)-U
        B=abs(orient+skew(6)-skew(3)-skew(4))
        C=symmetric(4)+symmetric(7)-symmetric(3)-symmetric(5)
        D=abs(skew(8)-skew(4)-skew(5))
        E=max(symmetric(5),0)
        for r,tau,gamma in [('.06','.015','0'),('.02','.00165','.0004'),('.003','.0015','.0009')]:
            r=Q(r)
            a=A+(not good[i])*Q(gamma)
            c=C+r*D+r*r*E-Q(tau)
            # For |t|<=r, the polynomial is bounded by a+B|t|+ct^2.
            assert a<0 and 2*a+B*r<=0 and a+B*r+c*r*r<=0,(i,r,float(a),float(B),float(c))
    for a,b in zip(scalar,V):
        print(a,'<',b,float(a));assert a<b
    print('three polynomial certificates and three scalar bounds verified, support',sum(good))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run(*sys.argv[1:])
