from bern import *
def go():
 q=Q;L=q('.06592374733');X=q('.00086')
 b=sy.Symbol('b')
 # T = 2 A(x)+4B(x) where A,B include 15/64
 assert 3*L/(1+X)>q('.1976')
 prove('T negative imbalance',3*L*(1+b)+4*b*q(45,512)-q('.1976')*(1+b)**2,[b],[(-X,0)])
 U=q('.173');Z=q('.036');M=q('.000299');V=q('.0000196')
 H=q('.0030');A=(q('.176'),q('.304'))
 assert all(q('.75')*(j-q('.24'))**2>H for j in A)
 a=sy.Symbol('a')
 for v in [U,Z]:
    J=2*v*(a-v)
    g=q('.24')*J+q('.75')*(a-q('.24'))**2-H-2*a*M
    for m in [g,g**2-V*a*J,4*q('.24')**2*J-V*a]:prove('profile',m,[a],[A])
 # move all labels simultaneously
 m=M/U
 assert U-Z-2*m>q('.03')/q('.064')*(q('.2521')-U+m)
 assert U-m>Z+m
 # Part size refinements from same V and E
 assert q('.2294')-m>q('.227')
 o=q('.000637')
 x=q('.227')
 for j in range(2):
    y=q('.24')-M/x
    lo=[q('.229'),q('.2294')][j]
    assert y>lo and (y-lo)**2*x>V
    x=lo
 assert (q('.2521')-q('.24')-o/x)**2*x>V
 assert (q('.28')-q('.2602')-o/x)**2*x*x>V*(1-x)
 assert (q('.2983')-q('.28')-M/x)**2*x*x>V*(1-x)
 # F35-rectangular cost estimate
 assert q('.000019103')/q('.03')<o and q('.000019103')/q('.064')<M
 # Codegree diagnostic lower bound in terms of E
 p=q('420872150221')/10**12
 w,d=sy.symbols('w d')
 J=(U-w)*(d-Z-w)*(p*(U+d)-(1-p)*Z-w)**2/q('.00232')
 prove('positive',p*(U+d)-(1-p)*Z-w,[d,w],[A,(0,Z)])
 prove('Lip',14+sy.diff(J,w),[d,w],[A,(0,Z)])
 assert (q('.24')-q('.229'))**2*U>V
 k=J.subs({w:0,d:q('.229')})
 E=M
 for i in range(3):
    factor=2*(U*k-14*E)
    assert factor>0
    E=q('.0000019661')/factor
    print('e step',i,float(factor),float(E))
 assert E<q('.0000181')
if __name__=='__main__':go()
