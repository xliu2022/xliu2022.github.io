"""Rational supporting hyperplane and scalar checks for the symmetric path class."""
from lower import Q,logbounds,profile,lower
from math import isqrt
m=10**50
num=10473995500820011791724159904931390910812221346661
lo=Q(num,m)
hi=Q(num+1,m)
def J(x):return Q(x)

def base(c):
    D=2-c
    l,r=logbounds(D)
    A=1-2*(c-Q(1,2))**2-3*D**2+4*D-1
    vals=[A/8+D**2*a/4 for a in (l,r)]
    grad=[(Q(1,2)-c-(D*a-D+1))/2 for a in (r,l)]
    return vals,grad

def cv(d,D,s):
    # L=int_0^d t^2/[2*(D-s*t)] dt, s=1 on odd steps. Differentiate w.r.t. c=2-D.
    q=d/D
    n=52
    a=sum(s**k*q**(k+3)/(k+3) for k in range(n))
    b=sum((k+1)*s**k*q**(k+3)/(k+3) for k in range(n))
    r=q**(n+3)/(1-q)
    return D**2*(a-r)/2, D*(b-r)/2,D*(b+r)/2

def check():
    c,*d=profile()
    assert len(d)==6 and lo<lower(c,d)
    d=[c]+d;D=2-c
    assert J('.26')<c<J('.36') and d[1]<J('.056')
    assert all(0<d[i]<J('.18')*d[i-1] for i in range(1,len(d)))
    vals,gr=base(c)
    obj=max(vals)
    # Gradients in c,d_1,...,d_6 before changing coordinates.
    g=[Q(0)]*7
    a=Q(1)
    alog=[Q(0)]*7
    for i in range(1,7):
        s=(-1)**(i+1)
        P=D-s*d[i]
        h=(d[i-1]+d[i])/a
        cost,dcmin,dcmax=cv(d[i],D,s)
        obj+=hi*h**4/48-cost
        gr=[gr[0]-dcmax,gr[1]-dcmin]
        for j in range(7):
            dh=Q(int(j==i or j==i-1))/a-h*alog[j]
            g[j]+=hi*h**3/12*dh
            alog[j]=(int(j==0)*(-1)-s*int(j==i))/P-alog[j]
        g[i]-=d[i]**2/(2*P)
        a=P/a
    # Tangent error is bounded by the 1-norm since every coordinate belongs to [0,1].
    err=max(abs(z+g[0]) for z in gr)+sum(abs(g[i])/(2*d[i]) for i in range(1,7))
    b=J('.056')
    for _ in range(5):
        b=Q(27,100)*Q(isqrt((b**3*10**160)//1)+1,10**80)
    assert b<J('1e-17')
    tail=hi/48*J('1.18')**4*b**4/(1-J('.18')**4)
    assert obj+err+tail<4*hi/3
    print('upper margin >',((4*hi/3-obj-err-tail)*10**60)//1,'/ 10^60')
    print('tangent residual (rounded up)',(err*10**60)//1+1,'/ 10^60')
    print('PASS symmetric-path optimum in',num,'..',num+1,'times 10^-50')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O')
    check()
