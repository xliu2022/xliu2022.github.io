"""All interval bounds use rational numbers. No tolerances are needed."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Enable assertions')
def h(v):
    a=next(t for r,t in [(20,0),(24,50),(27,100),(29,160)] if v<=F(r,100))
    return F(2796-a,100)-27*v-44*v*v-185*v**3-25*v**4
def delta(r):
    return 1-1/(1+r+r**2/2+r**3/6)
def good(m):
    return 1-1/(1+m+m**2/2+m**3/6+m**4/24+m**5/120)-F(2,5)**7/5040
def calculate(K):
    n=10**14
    assert F(28,100)-F(108,1000)*F(29,100)>F(248,1000)
    assert K/F(248,1000)<F(1,1000)
    assert h(F(29,100))>0
    assert K==F(225,10**6)
    assert K*400<F(108,100)*F(29,100)**2
    assert K/F(28,100)<F(1,1000)
    assert 20*F(29,100)<F(28,100)*200/F(108,100)
    assert 20*F(68,100)**2>9
    p=[]
    for V in range(1,291):
        v=F(V,1000)
        e=K-F(27,10000)*(v-F(1,1000))**2
        if e<=0:break
        q=F(28,100)-F(108,1000)*v
        def bound(e,u):
            return (((F(408,100)+F(81,100)*v)*e+F(10,n))*20**4/24+u*(1+v)**4/6)/h(v)
        def cost(m):
            return (1+v)*m/10+K/F(28,100)
        assert q>0 and cost(F(21,5))>q
        a=delta(F(21,5))-bound(e/q,5)
        b=delta(F(19,10))-bound(e*cost(F(21,5))/q,5)
        c=q-cost(F(19,10))
        d=delta(F(2,5))-bound(e,5)
        goal=bound(e,F(13,20))
        l,r=0,400
        while r-l>1:
            j=(r+l)//2
            if good(F(j,1000))>goal:r=j
            else:l=j
        m=F(r,1000)
        R=m/20
        z=2*R
        move=e/(F(2,5)*(1-v)-R)
        assert move<F(1,1000)<(1-v)/20
        U=F(155+41*v+14*v*v,400)
        N=F(20+23*v+11*v*v,400)
        scores=[]
        for i,(g,g1,g2,g3,y) in enumerate([(756,572,269,43,35),(372,315,188,37,28),(192,341,164,34,5)]):
            low=(g-g1*v-g2*v*v-g3*v**3-y*(1+v)**3)/8000
            second=(F(41,20) if i==0 else F(29,20))+F(68,100)*v
            loss=6*e+3*second*z**2+8*z**3
            loss+=3*z*U if i!=2 else 3*z*N+6*move*(U-N)
            scores.append(low-loss-F(9,n))
        p.append((V,r,a,b,c,d,good(m)-goal,*scores))
    for i in range(2,len(p[0])):
        s=min(p,key=lambda x:x[i])
        print("margin",i,s[0],s[1],float(s[i]))
    margins=[(min(row[i] for row in p)*10**8)//1 for i in (6,7,8,9)]
    assert margins==[84,4165909,117833,585409]
    print('Floors of scaled minimum margins, grid and three cross-pair tests',margins)
    print('K',K,'intervals',len(p))
    assert all(min(row[2:])>0 for row in p)
    assert len(p)==289 and K<F(27,10000)*F(289,1000)**2
    return p
if __name__=='__main__':
    calculate(F(225,1000000))
    print("PASS. All threshold comparisons hold.")
