"""Exact arithmetic for the mass losses, density clipping and scalar isolation."""
from fractions import Fraction as F
def verify():
    q=F
    # hypotheses needed after off-diagonal completion; allow slightly wider bounds
    a,b,s,t=map(q,['.229','.253','.260','.299'])
    X,Y=map(q,['.227','.250'])
    u=q('.0122')
    assert u*q('.229')**2>q('.000637') and 0<u<q('.013')
    assert q('.24')-q('.0093')-q('.000299')/a>X and q('.24')+q('.0093')<Y
    assert q('.0093')**2*a>q('.0000196')
    assert 1-(q('.24')+q('.0087'))/s>q('.04')
    assert 1-(q('.24')-q('.0087')-q('.000299')/s)/q('.2983')<q('.23')
    assert q('.0087')**2*s>q('.0000196')
    # exact seeded bounds
    assert 1-(q('.24')-q('.0087')-q('.000299')/s)/q('.2983')<q('.23')
    # rank approximation
    c=q('1.3');p=c-1;mu=q('3.415');r=q(1,7)
    assert (mu-2)**2>2 and mu<4
    assert 2*c*r/(44*p**4)<q('1.05')
    loss=6*c*r/(p**2)+(2+c+mu*c*(1+c)**2)*r*q('2.05')
    assert loss<22 and 1+mu*(2+c*c)<q('13.61')
    # decay in mixed pair Jensen and matched pairs
    wt=q('.998')
    assert (1-q('.00086'))**6>q('.994')
    assert (1-q('.00086')**2)**2*(1-q('.00086'))**2>wt
    assert 2*(1-b-t)-t>=q('.597')
    jc=wt*2*3*a*X*q('.597')/(t*(1-s)**2)
    V=jc*2*(1-t)**2/((1-t)**2+(1-s)**2)
    E=wt*(1-2*t)/(1-t)
    assert E>q('.0416')*q('13.61') and V>22*q('.0416')
    print('rank',float(loss),float(E),float(V))
    # Hessian, D, and loss in mass/ordinary density
    assert 3*q('.056')+q('.05')-q('.006')>q('.20')
    assert 3*q('.043')+q('.05')-q('.029')>q('.147')
    assert 2*q('.0224')+q('.029')+q('.003')-3*q('.016')<q('.029')
    assert (3*q('.088')**2+3*q('.01')**2)/2<q('.11')**2
    for k,grad,j in [('.20','.00055',0),('.147','.0011','.01')]:
        margin=q(k)/2-2*q('.029')**2/q('.065')-q(j)
        assert margin>0 and q('.11')**2*u < 4*margin*q(grad)
    # perturb W
    bound=q(45,16)*t*t*(2*t*(1-s)**2+2*t*(1-s)*(1-2*s))
    print('wgrad',float(bound))
    assert 2*bound**2<q('.26')**2
    wlo=q(45,8)*q('.263')**4*(1-q('.298'))**2
    assert wlo>q('.013')
    assert q('.0416')**2*q('.26')**2*q('.00016')/(4*q('.01'))<q('.0004')*wlo
    assert q(1,2)*q(2,15)**4 <q('.00016') and q(1,7)*3/4 < q(2,15)
    # polynomial root and value
    poly=lambda x:8635*x**3-20760*x*x+15372*x-2842
    L=q(27,100);R=q(28,100)
    for _ in range(142):
        m=(L+R)/2
        if poly(m)<0:L=m
        else:R=m
    assert poly(L)<0<poly(R)
    def low(x,y):
        w=(1-y)/3;v=x*6/7
        return q(45,8)*(6*w**4*(1-2*(1-x)/3)**2+6*w**2*x*v*(1-(1-x)/3-y*6/7)**2+x**4*(1-y)**2*6/343)
    assert q('.06592374733368769')<low(L,R)<low(R,L)<q('.06592374733368771')
    print('PASS arithmetic checks')
if __name__=='__main__':verify()
