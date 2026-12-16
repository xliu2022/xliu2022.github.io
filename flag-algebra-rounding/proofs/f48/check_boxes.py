"""Alternative certificate for the rooted bound. Python integers and adaptive boxes.
Uses a single common denominator, no rounding, and independently bisects the
coordinates rather than walking the C++ lattice."""
from math import lcm
import sys
if not __debug__:raise RuntimeError("Assertions required")
N=1000
# Coefficients for 5d(r) and 10e(r). The height is in 4*N**3 units.
Z=lcm(*range(1,16))**3
R=[(30*(r-1)*(r-2)*(Z//r**3),10*(r-1 if r<15 else r)*(Z//r)) for r in range(5,16)]
def value(a,U,h):
    u=4*a*U**4;v=h*U*U
    return max(c*u+d*v for c,d in R)
def root(a,x):
    p=min(a,x)
    return 3*p*(x*x if x<2*p else 4*p*(x-p))
def local(a,t,h,m):
    return 4*72*(Z//25)*a*min(m,t)**4+10*Z*min(h*m*m,h*t*t,3*m**3*t*t)
def check(stage):
    stack=[((435,565),(0,565),(0,565))]
    steps=0;reasons=[0]*4; margin=None
    while stack:
        box=stack.pop();steps+=1
        (L,x),(a,A),(b,B)=box
        y=N-L
        if a>x or b>y or b>A+24:
            reasons[0]+=1;continue
        simple=(x-a<=245 if stage==1 else a>=320 and x-a<=165 and B<=77)
        if simple and stage==1:
            reasons[1]+=1;continue
        P,V=(x,y) if stage==1 else (245,245)
        c=x-a;d=y-b
        HA=root(A,x);HB=root(B,y)
        # All expressions after multiplication by 4*Z*N**5
        t=max(0,L-500,500-x)
        required=4*Z*N**2*(217000000-20*(750000-180*t*t))
        rest=required-local(A,c,HA,P)-local(B,d,HB,V)-value(B,c,HB)
        if rest>value(A,d,HA):
            reasons[2]+=1;continue
        if simple and rest>value(A,d,4*N**3*(52*100+45*(x-500))//100000):
            reasons[3]+=1;continue
        width,i=max((v-u,j) for j,(u,v) in enumerate(box))
        assert width>1,(stage,box)
        l,h=box[i];k=(l+h)//2
        stack += [box[:i]+(child,)+box[i+1:] for child in [(l,k),(k,h)]]
    print('Adaptive proof',stage,'boxes',steps,'leaves by test',reasons,flush=True)
if __name__=='__main__':check(1);check(2)
