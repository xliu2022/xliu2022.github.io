"""Rational check of core deletion, Taylor gains, max-error contraction, final gain."""
from frobenius import *
import os,sys,json
from pathlib import Path
from rootgain import get
P=Path(os.environ['D'])/'mass'
def assert_eq(a,b):assert a==b,(a,b)
def split():
    raw,d,fs,H,diff,flip,err,G,C,g,f,fg,_=get()
    weights=np.load(P/'split334.npz')['t']
    B=32768
    assert weights.shape==(12346,28) and weights.dtype==np.uint16 and weights.max()<=B
    r=28*Q('.00334')
    obs={}
    gm=lambda y:ceilroot(Q(y))
    D=10**11
    def up(w,denom=D):return -(-w.numerator*denom//w.denominator)
    factors=[up((1+r*gm(v-Q(25,28))/5)**5)for v in [7,7,11,9,17]]
    a=r*gm(Q(1,5))
    rem=10*a**3+5*a**4+a**5
    k=Q('37.4')
    mm=Q('1000')
    for i in range(len(d)):
        # max C over nearest labels, also ignoring the zero-sum constraint on 2nd order terms
        charge=0
        for j,(p,u)in enumerate(zip(flip[i].tolist(),weights[i].tolist())):
            assert p!=i and obs.setdefault((i,p),u)==u
            a,b,c,h,q=f[i,j].tolist()
            charge+=u*u*(max(a,b)*factors[0]+c*factors[2]+h*factors[3]+q*factors[4])
        loss=r*gm(Q(int(G[i]),28))+r*r*min(2*int(diff[i]),gm(Q(int(C[i]),2)))+int(diff[i])*rem
        net=8640-int(fs[i])-loss-Q(charge,D*B*B*96)
        H0=Q(int(H[i]),1024)
        H1=H0+r*gm(H0*(1-H0/28))
        if not d[i]:assert H0==net==0
        else:
            assert H1>0 and net>=k*H1,(i,float(net),float(H1))
            mm=min(mm,net/H1)
    assert all(w+obs[j,i]==B for (i,j),w in obs.items())
    k0=k*120/28**4-5*((1+r)/28)**4
    print('checked pairs',len(obs)//2,'min',float(mm),'root gain',float(k0))
    assert k0>Q('.0072')
def core():
    T={k:[[Q(t)for t in u]for u in val] for k,val in json.load(open(P/'centered.json')).items()}
    e=Q('.000120')
    L=Q(38400,637421);U=Q('.061')
    p=lambda b:min(lower(r,b) for r in T['pair'])
    t=lambda i,b:max(upper(r,b) for r in T['tri'+str(i)])
    assert p(0)>Q('.01874') and p(Q('.01'))>Q('.01332')
    def gain(b,v,h):
        return 15*p(b)-30*(t(2,b)+h)*(h+v/h)-90*v
    def solve(g,maxw,b=1):
        T0=L*(1-maxw**5)-g
        q=max(6*T0,Q('.674')-Q('27.47')*b-184*b*b-880*b**3-4460*b**4)
        assert q>0 and T0>0
        # The Taylor estimate bounds L-T, rather than L(1-P6)-T.
        # Hence add LP6 on its branch. The Gram identity has zero residual.
        a=ceilroot(g/(6*T0),10**10)
        return a if q==6*T0 else min(a,ceilroot((g+L*maxw**5)/q,10**10))
    mx=Q('.99')
    for i in range(5):
        b=solve(15*e,mx)
        mx=min(mx,Q(1,28)+b)
    assert mx<Q('.12') and b<Q('.07165')
    print('prior b',float(b))
    h=Q('.041');c=Q('.001491')
    assert e/h<h and c<h and 2*c*h-c*c>e
    d=U*(1-(1-6*c)/(1-c)**6)
    v=e/(1-c)**2;w=h/(1-c)
    b=(b+c)/(1-c)
    for i in range(10):
        k=gain(b,v,w)
        g=d+max(0,-k)*v
        b=min(b,solve(g,Q(1,28)+b,b))
        if i in (0,2,5,9):print('core step',i,'gain',float(k),'b',float(b))
    r=Q('.00334')
    assert b+c<=r and b<Q('.001815')
    s=Q(1,28)+r
    a=165*s**2;t4=186*s**2
    k=Q('.0072')
    h=10*(1+t(0,r))*e/k
    assert h<Q('.180091')
    print('initial h',float(h))
    def up(q,scale=10**10):return Q(-(-q.numerator*scale//q.denominator),scale)
    for i in range(30):
        new=10*e/k*(t(1,r)+3*(a+h)*h+Q(3,2)*(t4+2*h)*(h+e/h)+4*h*h+3*e)
        h=min(h,up(new))
    assert h<Q('.033804')
    gain0=gain(r,e,h)
    print('repaired h',float(h),'net gain per error',float(gain0))
    assert gain0>Q('.037')
    print('PASS conditional energy threshold',e)
if __name__=='__main__':split();core()
