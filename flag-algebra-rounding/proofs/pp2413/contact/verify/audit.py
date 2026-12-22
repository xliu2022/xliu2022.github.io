"""Integer checks for the clipped cuts, omitted successes and short witnesses."""
from fractions import Fraction as Q

def test(M,N,L,r,S):
    # M,N,L are scaled by a common multiplier, q=1000*r/(105*S).
    # Need M W(f) <= N*f+L*( 2*(1-f)_+ + (q-(f-1)_+)_{+}^2/q ).
    # Compare values at endpoints and derivative zeros on the two pieces.
    D=105*S
    def check(a,b,c):
        return min(c,a+b+c)>=0 and (b>=0 or b<=-2*a or 4*a*c>=b*b)
    if not check(M*D,(N-2*M-2*L)*D,L*(2*D+1000*r)): return False
    if not check(L*1000*r,(N-2*L)*1000*r,(N-M)*D+L*1000*r):return False
    return True

def cross():
    S=100000
    # x=.96, V is taken on a uniform grid. Use the chord of m(V,s*t)
    # between s=0 and s=1, and Bernstein coefficients in s of degree 2.
    X=96000
    count=0
    for r in range(0,48000,200):
        t=S+r+200-X
        for V in range(200,X+1,200):
            A=X-V+200
            # m(V,0) and m(V,t) in units 1/(4 V S)
            m0=V*V
            m1=(V+t)**2 if t<=V else 4*V*t
            # coefficients of A*m(V,s*t)+t^2*s*(1-s), units 1/(8 V S^2)
            for i,z in enumerate((2*A*m0,A*(m0+m1)+4*V*t*t,2*A*m1)):
                # Multiply by 800 V S^2
                M=576*z
                N=(100*S-34*A-17*(2-i)*t)*8*V*S
                L=37*r*8*S*S
                if not test(M,N,L,r,S):
                    raise ArithmeticError((r,t,V,i,z))
                count+=1
    print('Clipped cuts by chords and Bernstein coefficients',count)

def remainder():
    # beta integer in units 1/1000. z,u in units of 1/2000
    S=2000
    total=0
    for z in range(0,960,2):
        beta=0
        for u in range(80,560):
            H=u+1+z+2
            # common multiplier 108000 S^3
            M=5760*H*H*min(4*H,27*(u+1-80))
            L=5400*z*S*S
            while not test(M,beta*108*u*u*S,L,z,S):
                beta+=1
                if beta>=5000: raise ArithmeticError((z,u))
        total+=beta
    if total>146000: raise ArithmeticError(total)
    print('Remainder upper bound per million',total)

def short():
    H=Q(34,100)
    g=Q(4365,10**6)
    T=Q(17,1000)
    s=Q(577,1000)
    if not (Q(105,1000)*Q(289,1000)>T*Q(1731,1000)): raise ArithmeticError()
    if not 2*g*(Q(28,100)*H)**2/T<Q(5,1000):raise ArithmeticError()
    for h,e,k in [(Q(8,100),Q(1,2),Q(4,100)),(Q(52,100),Q(48,52),Q(4,100)),(Q(8,100),Q(4,10),Q(5,100))]:
        w=h*H
        if not 12*g*w<k*s*(e-Q(56,100)*w/s)**3: raise ArithmeticError((h,e))
    w=Q(8,100)*H
    if not 1-Q(112,100)*w*w/T>Q(94,100):raise ArithmeticError()
    if not 2*g*w*w<Q(2,1000)*Q(94,100)*Q(6,10)**2*T:raise ArithmeticError()
    if not Q(1,1)/Q(1731,1000)>s:raise ArithmeticError()
    if not (1+Q(28,100)*H*Q(52,100))**2<4*Q(28,100):raise ArithmeticError()
    print('Short pairs and scalar constants passed')

if __name__=='__main__':
    short()
    cross()
    remainder()
