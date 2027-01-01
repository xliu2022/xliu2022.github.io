"""Strong curvature in group masses; all constants rational."""
from bern import *
from itertools import product
x,y,z,w,t,u=sy.symbols('x y z w t u')
D=('.227','.250');O=('.987',1);special=[('.92','.96'),('.77','.92')]
k=Q(45,8);m=k/2
a=x/t;b=y/t;c=z/u;d=w/u
def f(x,y):return x*y*(1-x-y)**2
def e(x,y):return y*(1-x-y)*(1-3*x-y)
def n(x,y):return y*(6*x+4*y-4)
def p(x,y):return 1-4*(x+y)+3*(x+y)**2+2*x*y
def run():
    aa=k*(f(y,w)+b*d*t*u*p(x,z))
    ab=k*(c*u*e(w,y)+b*t*e(x,z))
    ii=k*b*d*t*t*n(x,z)
    ij=k*t*(c*e(y,w)+d*e(x,z))
    di=k*x*y*z*w/u*(2-x-y-z-w)
    den=k*b*b*(1-t)**2*t*((1-b)**2+1-6*a+6*a*a)
    off=2*k*a*b*(1-t)**2*t*((1-b)*(1-2*b)+(1-a)*(1-2*a))
    self=m*a*a*b*b*(1-t)**2*t*(2-a-b)
    v=[x,y,z,w,t,u];vs=[x,y,t]
    for l,S in enumerate(special):
        for T in [O,S]:
            # diagonal terms in a row of the Hessian
            prove('diag',sy.cancel((Q(['.006','.029'][l])-den-off)*t**3),vs,[D,D,T])
            prove('Dii',sy.cancel((Q('.003')-self)*t**4),vs,[D,D,T])
        for I,J in [(O,O),(O,S),(S,O)]:
            B=[D]*4+[I,J];mark=Q(['-.056','-.043'][l])
            prove('Dij+',sy.cancel((Q('.029' if J!=O else '.0224')-di)*u),v,B)
            prove('Dij-',sy.cancel((di-Q('.016'))*u),v,B)
            for r,q,j in product((-1,1),repeat=3):
                g=ii+r*(aa-Q('.05'))+q*(ab-Q('.013'))+j*(ij-Q('.013')/3)
                prove('mixed',sy.expand(t*u*(mark-g)),v,B)
    print('curvature complete')
if __name__=='__main__':run()
