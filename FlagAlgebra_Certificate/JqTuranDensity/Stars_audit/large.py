"""Independent arithmetic audit of Sections 6-9. Python standard library.
Exact polynomial division in x=q-9 instead of interpolation at 9,...,25.
For q=8, direct interval bounds in the Bernstein basis.
"""
from fractions import Fraction as Q
from math import comb

def require(b,why):
    if not b: raise ArithmeticError(why)
def trim(x):
    while len(x)>1 and not x[-1]: x.pop()
    return tuple(x)
def plus(a,b):
    r=[Q(0)]*max(len(a),len(b))
    for p in (a,b):
        for i,v in enumerate(p): r[i]+=v
    return trim(r)
def times(a,b):
    r=[Q(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b): r[i+j]+=v*w
    return trim(r)
def divide(a,b):
    require(any(b),'zero denominator')
    r=[Q(0)]*max(1,len(a)-len(b)+1)
    while len(a)>=len(b) and any(a):
        shift=len(a)-len(b)
        r[shift]=a[-1]/b[-1]
        a=plus(a,[Q(0)]*shift+[-v*r[shift] for v in b])
    require(not any(a),'nonzero polynomial remainder')
    return trim(r)
class Rat:
    def __init__(self,n,d=(Q(1),)):
        self.n = n if isinstance(n,tuple) else (Q(n),)
        self.d = d
    def __add__(self,b):
        b=lift(b)
        if self.d==b.d: return Rat(plus(self.n,b.n),self.d)
        return Rat(plus(times(self.n,b.d),times(b.n,self.d)),times(self.d,b.d))
    __radd__=__add__
    def __neg__(self): return Rat(tuple(-x for x in self.n),self.d)
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        b=lift(b)
        return Rat(times(self.n,b.n),times(self.d,b.d))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=lift(b)
        return self*Rat(b.d,b.n)
    def __rtruediv__(self,b): return lift(b)/self
    def __pow__(self,k):
        r=Rat(1)
        for _ in range(k): r=r*self
        return r
    def polynomial(self):
        require(self.d[0]>0 and min(self.d)>=0,'denominator sign')
        return divide(self.n,self.d)
def lift(t):
    return t if isinstance(t,Rat) else Rat(t)
X=Rat((Q(0),Q(1)))
def bernstein(p,start,end,depth=0):
    n=len(p)-1
    power=[sum(p[j]*comb(j,i)*start**(j-i) for j in range(i,n+1))*(end-start)**i for i in range(n+1)]
    coeff=[sum(power[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
    if min(coeff)>0: return 1,min(coeff)
    require(depth<16 and coeff[0]>0 and coeff[-1]>0,'Bernstein check')
    mid=(start+end)/2
    l,lo=bernstein(p,start,mid,depth+1)
    r,ro=bernstein(p,mid,end,depth+1)
    return l+r,min(lo,ro)

def compute(q):
    general=isinstance(q,Rat)
    t=q+1
    m=t*t-t+1
    u=1/t
    c=1-u
    p=q*q/(m+1)
    eps=c-p+1/(10000*m)
    a=Q(8,25)
    if general:
        cap=Q(8,5)/m
        h=a
        L=(m+1)/(2*m)-Q(1,5000)
        k=Q(37,20)
        W=q**3*t**5*m**2*(m+1)*(m-20)
    else:
        cap=Q(27,1250)
        h=Q(49,100)
        L=Q(1267,2500)
        k=Q(46,25)
    eta=2*m/(m+1)
    A=4*c/q**2+(1-2*u)/q
    B=2/q**2+1/q
    C=(q-1)/q
    D=L-A
    H=c*(2*(1-cap)-a)-4/q**2
    N=3-eta*(h-3*cap)
    dmargin=1-eta*L
    def bound(b,d):
        return (1-2*u-1/q)*b*b+2*b/q+u-1/q+d
    def derivative(b,d):
        return (C-B)*bound(b,d)+B*(2*u*d+4*u*b-u*u-3*u*b*b)-2*D*(b-u)
    def preliminary(l,r,s):
        return [s-(1-c+eps)/(1-l)]+[z*(2*c-2*l-c*z)-eps for z in (r,s)]
    groups=[preliminary(a,cap,Q(1,5)),[h-4*cap,N,dmargin-Q(9,100000),
        eta*(H-2*cap)-2-N*4*cap/(h-4*cap),C-B,D,1-a-k*u,(C-B)*(1-2*u-1/q)-3*u*B]]
    for z in (eta*c-2*p/(1-1/m),eta*c-c-p, A-(1+2*u)/q, u*u-(c+u*u)/m,
              2*c*c/q**2-u*c/q-u*u):
        require(not any(lift(z).n),'common cancellation')
    if general:
        H0=bound(k*u,eps)
        lam=Q(83,200)
        groups.append([-derivative(k*u,eps),-derivative(1-a,eps),H0,
           lam-(3-2*u)*u-(3-2*u)**2*H0/(12*lam),D-C*lam])
        print('q = 9+x. Coefficients of W1 times each expression in the ordinary power basis.')
        for i,group in enumerate(groups):
            positive=0
            for j,value in enumerate(group):
                coeff=(W*value).polynomial()
                require(len(coeff)<=17 and min(coeff)>=0 and coeff[0]>0,'q>=9 positivity')
                positive+=sum(x>0 for x in coeff)
                print('Group',i+1,'item',j+1,'degree',len(coeff)-1,'positive constant',coeff[0])
            print('Positive power coefficients:',positive,'of',17*len(group))
        for extra in (Q('.022')-cap,Q('.025')-eps, eta*c*(1-cap)-1, 2*(c-a)-c*cap-2*eps,
                      p-eps-3*cap-Q(3,4),c-p,1/(10000*m)-1/(10**7*m**4)):
            require(extra.n[0]>0 and min(extra.n)>=0 and extra.d[0]>0 and min(extra.d)>=0,'extra bound')
        return
    z=Q('.032')
    w=Q('.88')
    gamma=Q('.136')
    omega=Q('.016')
    beta=B/C
    alpha=3-2*beta-(2-beta)*u
    groups[0]+=preliminary(h,z,Q('.27'))
    groups.append([eta*omega-(N/(h-4*cap)+eta)*cap*(h-a),2*(c-a)-c*cap-2*eps,1-z-h-k*u,
                   -derivative(1-z-h,eps)-omega,-derivative(1-a,eps)-omega,
                   2*(k*u-u-eps)-gamma,1-z-eps/gamma-(1-a)/w,C-B+2*u*B-D,
                   D*eps-derivative(k*u,eps),D*eps-derivative(w,eps),(2-beta)*u-beta,alpha])
    require([10**6*min(g)//1 for g in groups]==[135,7,31],'boundary constants')
    require(eta*c*(1-cap)>1 and p-1/(10**7*m**4)-3*cap>Q(3,4),'q=8 auxiliary')
    print('q=8. Group minima times 10^6 rounded down:',[10**6*min(g)//1 for g in groups])
    left=Q(0)
    for right,s,l in [(Q('.017'),Q(1),Q('3.64')),(Q('.021'),Q('.95'),Q('3.562')),
                      (Q('.023'),Q('.95'),Q('3.573')),(eps,Q('.95'),Q('3.578'))]:
        require(left<right,'interval order')
        ref=s*u
        lam=l*u
        capH=bound(k*u,right)
        require(capH>0,'H*')
        poly=(lam-2*beta*ref-alpha*X+3*(lam+beta*X)*(X-ref)**2/capH).polynomial()
        count,low=bernstein(poly,Q(0),k*u)
        intercept=lam*t*(u-ref)**2+beta*(u-ref)**2
        slope=lam+2*beta*(u-ref)
        for d in (left,right):
            require((D-C*slope)*d>=C*intercept,'conversion')
        print('Interval',left,right,'Bernstein leaves',count,'strict lower bound',low)
        left=right

compute(9+X)
compute(Q(8))
print('PASS. Exact polynomial signs, cancellations, q=8 cubic and affine conversion.')
