"""Exact two-case verification for the .2 path criterion, k = 10.
No dependencies. All quantities are integer multiples of 10^-11.
All divisions in the analytical test are directed explicitly.
"""
from functools import lru_cache
from math import isqrt
if not __debug__:
    raise RuntimeError("Checks require assertions")
Q = 10**11
def low(a,b): return a*b//Q
def up(a,b): return -((-a*b)//Q)
def div(a,b): return a*Q//b
def quo(a,b): return -((-a*Q)//b)
def hi(a,b): return -((-a)//b)
@lru_cache(200000)
def ex(a):
    # Upper bound for exp(a/Q), 0 <= a/Q <= 4.
    # In the Horner scheme, all terms from degree 12 onwards
    # are bounded by twice the degree-12 term.
    assert 0 <= a <= 4*Q
    b = 2*Q
    for i in range(12,0,-1): b = Q + hi(a*b,Q*i)
    return b
@lru_cache(200000)
def el(a):
    assert 0 <= a <= 4*Q
    b = Q
    for i in range(9,0,-1): b = Q + a*b//(Q*i)
    return b

def minmul(a,b,c):
    return low(a, b if a >= 0 else c)

def sqlo(a): return isqrt(a*Q)
def sqhi(a): return 1+isqrt(a*Q)

@lru_cache(200000)
def loss(Z,j):
    # Upper bound for 1+(1-a)Z-(1-a Z)exp(Z), a=2/3 or 1/2.
    # This is increasing. The exponential lower bound suffices.
    if not j:
        return hi(3*Q*Q+Q*Z-(3*Q-2*Z)*el(Z),3*Q)
    return hi(2*Q*Q+Q*Z-(2*Q-Z)*el(Z),2*Q)

def scalar_inputs():
    # Exact bounds that accompany the analytic reductions.
    from fractions import Fraction as f
    z=f(28,37)
    assert z<f('.757')
    assert (1-z-f(1,2)**9)*f(el(int(z*Q)),Q)>f('.512')
    assert 3*f(Q,el(2*Q))<f('.512')
    assert f(Q,el(82**2*Q//10000))<f('.512')
    assert 1-z-f('.00003')>f('.24')
    assert (f(3,10)**9)<f('.00003')
    assert 1/(4*(1-z-f('.00003'))*(f(100,37)-1))<f('.61')
    assert 1+f('1.415')*f('.82')+f('.75')*f('.82')**2<3
    assert f('1.415')**2>2
    assert f('1.414')*(3*f('.75')-2)>2*f('.75')*(1-f('.75'))*f('.82')
    assert f('1.414')**2<2
    assert (3*f('.37')-1)>f('.37')*(1-2*f('.37'))*f('.82')
    for a,err,ep in ((f('1.7'),f('.000003'),f('.02')),
                     (f('2.3'),f('.00004'),f('.02')),
                     (f(3),f('.00025'),f('.2'))):
        assert (a/10)**9+z*5*(a/9)**9<err
        assert a**10/(2*7**7*f('.24'))<ep
    assert f(64,720)+f(4,120)<f('.124')
    assert f(ex(Q),Q)**4<f('54.6')
    assert f('1.14')*f(Q,el(14*Q//100))<f('.996')
    assert f('.37')/f('.996')<f('.372')
    assert f('.003')/f('.996')**2<f('.0031')
    assert f('.37')/f('1.14')*(1-f('.37')/(2*f('1.14')))>f('.27')
    assert f('.73')/f('.996')+f('.000003')+f('.003')*f(ex(3*Q),Q)<1
    star=2*f('.372')*f('1.14')*(1/(4*f('.996'))+f('.00004')/f('.996'))
    assert f('.996')*(1-f('.372')-f('.0031')/2-star)/f('1.14')**2-f('27.3')*f('.003')>f('.2')

    # Additional bounds for the large harmonic component.
    assert f(144,1000)/(1-f(117,1360))<f('.16')
    assert f(16,27)<z
    assert (1-f('.16')-f(1,2)**9)>f('.512')
    assert f('.27')/f('1.14')*(1-f('.27')/(2*f('1.14')))>f('.20')
    assert f('.80')/f('.996')+f('.000003')+f('.003')*f(ex(3*Q),Q)<1

def verify(high):
    scalar_inputs()
    t=(27 if high else 37)*Q//100
    p=Q//10 if high else Q//5
    c=(16 if high else 28)*Q//100
    B0=Q*3//10**5
    mz=quo(c,t)
    boxes=[(0,mz,0,c,0,mz+B0,0,Q*82//100)]
    stats=[0]*6
    total=0
    while boxes:
        total+=1
        z,Z,d,D,s,S,x,X=boxes.pop()
        D=min(D,c-low(t,z))
        Z=min(Z,quo(c-d,t))
        if d>D or z>Z or D+Z<Q*3//1000:
            stats[0]+=1
            continue
        if high:
            # Use m <= 0.1 and J <= 2D. No harmonic incidence term occurs.
            dc=D
        else:
            # The harmonic component is bounded using the partial objective.
            v=d+low(t,z)
            u=p//2
            for j0 in (3,4,6,9,13,17):
                a0=Q*j0//100
                bb=Q+t+a0
                den=bb-hi(v*(Q+a0),8*a0)
                assert den > 0
                u=min(u,quo(up(p,bb)-v,den))
            assert den>0 and 0<=u<=p
            dc=min(D,hi(2*D+sqhi(up(2*up(D,Q+t),u)),4))
        S=min(S,dc+Z+B0)
        if s>S:
            stats[0]+=1
            continue
        r,R=Q-S,Q-s
        E,e=ex(Z),el(z)
        w=div(el(s),ex(up(X,X)))
        W=quo(ex(S),el(low(x,x)))
        v=div(low(r,el(S)),ex(up(X,X)))
        V=quo(up(R,ex(s)),el(low(x,x)))
        if low(Q-Z-dc-B0,e)>V:
            stats[1]+=1
            continue
        xx=up(X,X)
        a=Q+hi(1415*X,1000)+hi(3*xx,4)
        h=Q+X+hi(37*xx,100)
        a2=max(r,Q-hi(1415*X,1000))
        A2=max(R,Q-1415*x//1000)
        r2=(r+a2)//2
        R2=hi(R+A2,2)
        ell=sqlo(low(r,a2))
        assert 0<ell and a<3*Q
        eta=div(t,a)
        q=eta-hi(eta*eta,2*Q)
        delta=quo(t,r)
        ep=Q//50 if a<=23*Q//10 else Q//5
        err=Q*3//10**6 if a<=17*Q//10 else (Q*4//10**5 if a<=23*Q//10 else Q//4000)
        Edev=up(S,S)+up(2*Q+hi(4*(a-Q),3),xx)
        factor=ex(hi(41*X,100))
        L=up(a,factor)
        c2=273*Q//10
        if L<=3*Q:
            w0=quo(up(ex(S+hi(246*X,100)),a),e)
            c2=min(c2,hi(max(hi(124*a**6,1000*Q**5),up(up(max(Q,hi(L,2)),w0),factor)),2))
        cost=up(D,c2)
        common=Q-V-up(E,err)
        cz=minmul(Q-up(W,Q-q),z,Z)
        base0=common-loss(Z,0)+cz//3
        base1=common-loss(Z,1)+cz//2
        core=[]
        for side in h,ell:
            bu=quo(Q,low(side,side))
            bl=div(Q,up(side,side))
            y=div(2*Q,side)
            Y=quo(2*Q,side)
            B=up(bu,D)
            f=minmul(Q-B,y,Y)-up(2*t,bu)
            xa=up(up(t,bu),2*Q+quo(up(a-r,a-r),low(r,a)))
            fm=f-hi(xa,2)
            g=f-hi(xa*(Q+delta),2*Q)
            sm=minmul(minmul(fm,v,V),d,D)+minmul(minmul(q-B,v,V),z,Z)-up(p,E)
            eq=(minmul(minmul(2*f-hi(xa,2),v,V)-2*E,d,D)
                +minmul(minmul(q-B,v,V)+low(t,low(w,Q-q)),z,Z)-up(p,E))
            add=div(eq,8*(r2 if eq<0 else R2))
            cB=minmul(Q-hi(B,2),bl,bu)
            x1=up(t,up(bu,4*Q+quo(Edev,r))-y)
            x2=up(bu,delta+hi(2*B*R,t))
            x3=up(up(t,bu),quo(Q,r)+quo(Q,a2))
            core.append((sm,add,cB,x1,x2,x3,minmul(g,v,V)))
        if all(row[0]>0 for row in core):
            stats[2]+=1
            continue
        def exclude():
            for kind in 1,0:
                m=4 if kind else 3
                common0=base1 if kind else base0
                lam=div(Q,8*R2) if kind else 0
                ca=max(Q,hi(quo(a,r)+ep,m))
                # Same X bound and the same tangent at both B endpoints.
                for col in (3,5,4):
                    vals=[]
                    for row in core:
                        h0=row[2]-hi(ca*row[col],2*Q)
                        ph=minmul(h0,v,V)-hi(up(E,cost),m)
                        fixed=common0+(row[1] if kind else 0)
                        vals.append((fixed,ph,row[6]))
                    if all(fix+minmul(ph-hi(2*E,m),d,D)>0 for fix,ph,g0 in vals):
                        return 3
                    if high:continue
                    for paid in (True,False):
                        for l in (3,5,2,7,1,10,16):
                            pen=up(E,up(u,max(0,hi(Q*l,4*m)-lam)))
                            for fix,ph,g0 in vals:
                                J=E+hi(2*up(E,Q+t)-(2*l+1)*(g0 if paid else 0),4*l)
                                if fix+minmul(ph-hi(J,m),d,D)-pen<=0:
                                    break
                            else:
                                return 4 if paid else 5
            return 0
        reason=exclude()
        if reason:
            stats[reason]+=1
            continue
        lengths=(Z-z,3*(D-d),S-s,X-x)
        i=2*lengths.index(max(lengths))
        box=[z,Z,d,D,s,S,x,X]
        assert box[i+1]-box[i]>=4,(total,box,core,stats)
        mid=(box[i]+box[i+1])//2
        copy=box.copy()
        copy[i]=mid
        box[i+1]=mid
        boxes.extend((copy,box))
    expected = [25,6,313,5487,0,0] if high else [133,372,0,630,17564,3340]
    assert total == 2*sum(stats)-1 and stats == expected
    print("Verified",total,"boxes. Counts by exclusion method",stats)
if __name__=='__main__':
    verify(False)
    verify(True)
