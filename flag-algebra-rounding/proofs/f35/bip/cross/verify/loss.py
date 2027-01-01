"""Inequalities for the gain from filling missing pairs between different labels."""
from nominal import *
b,t,r=sy.symbols('b t r')
M=('.176','.304');B=('.227','.250');E=Q('.0000181');L=Q('.998');R=Q('1.002')
def rangecheck(name,f,V,T,l=None,r=None):
    if l is not None:prove(name+' low',f-Q(l),V,T)
    if r is not None:prove(name+' high',Q(r)-f,V,T)
def run():
    q=Q
    # side mass factors
    assert (1-q('.00086')**2)**2*(1-q('.00086'))**2>L
    assert (1+q('.00086'))**2<R
    # comparison of derivative estimates in both directions
    for p in B: assert L*((1-q('.299'))*Q(p)*(2-2*Q(p)-q('.50')-Q('.304'))-q('.005'))>q('.111')
    assert q('.25')*q('.546')*q('.092')<q('.014') and 2*q('.002')*q('.014')<q('.00006')
    assert q('.299')-q('.173')<q('.13')
    V=q('.0000196')+E**2/q('.229')
    assert V<q('.00002')
    # expansion of the loss per shared non-neighbour
    z=u+s;f=u*s*(1-z)**2;k=(1-z+h)**2*(u-h)*(s-h)
    P=sy.cancel((f-k)/h)
    assert sy.expand(P.subs(h,0)-K(u,s))==0
    prove('K positive',P,[u,s,h],[M,M,(0,'.072')])
    prove('dK',sy.diff(P,h)+q('.36'),[u,s,h],[M,M,(0,'.072')])
    prove('K tangent',P.subs(h,q('.036'))-K(u,b)-Kx(b,u)*(s-b)+8*(s-b)**2,[u,s,b],[M,M,B])
    assert sy.expand(K(u,s)-K(u,b)-Kx(b,u)*(s-b)-(s-b)**2*(-2+5*u+2*b+s))==0
    prove('K concave',-sy.diff(P,h,2),[u,s,h],[M,M,(0,'.072')])
    rangecheck('tangent slope',Kx(b,u),[u,b],[M,B],'-.45',0)
    # 4+eps variance, e^2 losses
    assert q('.45')**2*q('.13')/(4*q('.0035'))+q('.45')+q('.36')+q('.5')<4
    assert q('.0035')+8*E+V<q('.005')
    # absolute derivative bounds for varying the masses in the two endpoint expression
    M2=('.15','.327')
    rangecheck('mass K',K(u,s),[u,s],[M2,B],0,'.11')
    rangecheck('mass Kx',Kx(u,s),[u,s],[M2,B],'-.45',0)
    rangecheck('mass Ky',Kx(s,u),[u,s],[M2,B],'-.49',0)
    rangecheck('m1',sy.diff(m(u,s),u),[u,s],[B,B],'-.42','-.33')
    rangecheck('m2',sy.diff(m(u,s),s),[u,s],[B,B],'-.14',0)
    # F_m must still exceed .065 as the exposure to missing edges is small
    assert q('.06592374733')-q(45,8)*E*(q('.00006')+2*(q('.014')+R*q('.299')**2+q('.016')*q('.036')*q('.111')/q('.095'))+8*R*E)>R*q('.065')
    assert q('.304')-q('.227')<=q('.077') and q('.25')-q('.176')<=q('.077')
    assert q('.2294')>q('.229') and q('.2983')<q('.299')
    assert (q('.24')-q('.227')-E/q('.229'))**2*q('.229')>q('.0000196')
    assert (q('.250')-q('.24'))**2*q('.229')>q('.0000196')
    assert 1-q('.250')/q('.2602')<q('.04') # need tighter y4 and a4
    assert q('.2602')*(1-q('.04'))>q('.24') and (q('.2602')*(1-q('.04'))-q('.24'))**2*q('.2602')>q('.0000196')
    assert (q('.24')-E/q('.2602')-q('.2983')*(1-q('.23')))**2*q('.2602')>q('.0000196')
    assert q('.000637')/q('.229')**2<q('.0122')
    prove('mixed',-sy.diff(f,u,s),[u,s],[B,B])
    assert 7*q('.25')-2+q('.077')<0
    assert sy.diff(f,u)==m(u,s) or sy.expand(sy.diff(f,u)-m(u,s))==0
    assert sy.expand(K(u,s).diff(u)-Kx(u,s))==0
    assert sy.expand((K(u+v,s)-K(u,s)-Kx(u,s)*v)-v**2*(-2+3*u+5*s+v))==0
    # absolute derivative checks
    a=q('.299');z=q('.036');U=q('.327');J=q('.182');V0=1-q('.227');p0=q('.324');q0=q('.161')
    assert 1-a-2*q('.126')-z>0
    assert a*q('.23')+q('.077')+z<J and q('.227')-q('.077')-z>0
    assert (1-a)*q('.33')-q('.45')*U>0 and (1-q('.229'))*q('.42')<p0
    assert q('.49')*U<q0 and q('.14')*a<q('.042')
    assert R*J*V0**2<q('.111')
    assert p0+R*a*2*J*V0<q('.410') and R*a*(q('.23')*V0**2+2*J*V0)<q('.410')
    assert a*(p0+R*a*V0**2)<q('.151') and a*(q0+q('.11'))<q('.082') and a**2*q('.14')<q('.013')
    assert 2*(q('.28')**2+q('.53')**2)+4*q('.06')**2<1 and q('.151')+q('.082')<q('.27')
    # quadratic error at central pair
    rangecheck('center Kx',Kx(u,s),[u,s],[B,B],'-.41',0)
    assert -2+8*q('.227')-q('.077')>=-q('.27')
    assert q('.111')-(q('.27')*q('.327')+q('.41'))*q('.036')>q('.090')
    # normalized spectral correction
    d=q('.75');AA=1/(4*d*(1-d));BB=2*AA+1/d
    assert 2/d**4<q('6.4') and (5*BB+4*AA/d**2)/7<q('4.3')
    assert L*(1-2*q('.299'))/(1-q('.299'))>q('.0416')*q('6.4')
    assert q('.0416')*q('4.3')*q('.299')*(1-q('.260'))**2/2<q('.016')
    # bound W(c,c) replacement through extra mass loss
    assert q('.0416')**2*q('.26')**2*q('.00016')/(4*q('.001'))<q('.0004')*q('.013')
    P=q(45,8)
    for k,g,l,allow,far in [('.2','.00055','.003','.014',False),('.147','.0011','.009','.007',False),('.147','.0011','.009','0',True)]:
        r0=q(k)/2-2*q('.029')**2/q('.065')-q(l)-(q('.001')if q(k)<q('.2')else 0)
        assert r0>0 and q('.11')**2*q('.0122')< 4*r0*(q(g)-q('.27')*P*E)
        neg=(6+8*R)*E+P*E/(4*q(l))
        assert q(allow)>neg if not far else P*E*neg<q('.06592374733')-q('.0659224')
    print('arithmetic for cross losses OK')
if __name__=='__main__':run()
