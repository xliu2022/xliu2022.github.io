"""Cover the possible part masses for a global maximum, using outward integer bounds."""
from math import prod

S=10**8
LOWER=6289542  # L is strictly between LOWER/S and UPPER/S, as is the old upper bound.
UPPER=6289545

def down(*x):
    return prod(x)//S**(len(x)-1)

def ceil_div(a,b):
    return -((-a)//b)

def up(*x):
    return ceil_div(prod(x),S**(len(x)-1))


def mass_bounds(box,eps):
    (a,A),(s,Smax),(d,dmax),(f,fmax)=box
    t,T=S-A,S-a
    u,U=down(a,s),up(A,Smax)
    v,V=down(a,S-Smax),up(A,S-s)
    if d>U or f>V:return None
    low=[(u+d)//2,max(0,u-dmax)//2,(v+f)//2,max(0,v-fmax)//2]
    high=[ceil_div(U+dmax,2),ceil_div(U-d,2),ceil_div(V+fmax,2),ceil_div(V-f,2)]
    # Interval enclosures of the products within each opposite pair.
    p_lo=max(0,down(u,u)-up(dmax,dmax))//4
    p_hi=ceil_div(up(U,U)-down(d,d),4)
    q_lo=max(0,down(v,v)-up(fmax,fmax))//4
    q_hi=ceil_div(up(V,V)-down(f,f),4)
    h5_lo=30*(down(p_lo,p_lo,v)+down(q_lo,q_lo,u))
    h5_hi=min(30*(up(p_hi,p_hi,V)+up(q_hi,q_hi,U)),ceil_div(5*up(A,A,A,A,A),32))
    # An extra induced F after perturbation needs at least two erroneous pairs.
    min_clean=LOWER-15*eps//2
    v0,V0=down(A,S-A),up(a,S-a)
    outer=ceil_div(30*up(V0,S-4*v0+2*up(V0,V0)),32)
    if outer<min_clean or 6*up(T,h5_hi)+ceil_div(30*up(A,T,T,T,T,T),32)<min_clean:
        return None
    # Nonnegative decomposition of a^5*(5/32)-h5.
    pr_lo,pr_hi=down(u,v),up(U,V)
    dev=max(0,down(a,a)//6-pr_hi,pr_lo-ceil_div(up(A,A),6))
    d2=down(d,d);f2=down(f,f)
    loss=90*down(a,dev,dev)//16
    loss+=30*(down(v,d2,max(d2,2*down(u,u)-up(dmax,dmax)))+
              down(u,f2,max(f2,2*down(v,v)-up(fmax,fmax))))//16
    if 6*down(t,loss)>15*eps//2:return None
    # Each standard insertion has rooted density <= the global maximum.
    if h5_lo>UPPER+10*eps:return None
    hmax=[]
    for i in range(4):
        axis_lo,axis_hi,other_lo,other_hi=(v,V,q_lo,q_hi) if i<2 else (u,U,p_lo,p_hi)
        h=12*up(high[i],high[i^1],high[i^1],axis_hi)+6*up(other_hi,other_hi)
        h0=12*down(low[i],low[i^1],low[i^1],axis_lo)+6*down(other_lo,other_lo)
        if 5*down(t,h0)>UPPER+10*eps:return None
        hmax.append(h)
    r_out=h5_hi+ceil_div(25*up(A,T,T,T,T),32)+up(T,T,T,T,T)
    missing=sum(down(x,max(0,LOWER-10*eps-5*up(T,h)-ceil_div(5*up(T,T,T,T,T),32)))
                for x,h in zip(low,hmax))
    missing+=down(t,max(0,LOWER-10*eps-r_out))
    if missing>5*eps:return None
    return low+[t],high+[T]


def cover(eps,mesh=256,last_tie=False):
    pending=[[(S//2,S),(S//2,S),(0,S),(0,S)]]
    tested=0
    kept=[]
    while pending:
        box=pending.pop()
        tested+=1
        mass=mass_bounds(box,eps)
        if mass is None:continue
        widths=[b-a for a,b in box]
        i=3-widths[::-1].index(max(widths)) if last_tie else widths.index(max(widths))
        if widths[i]<=S//mesh:
            kept.append((box,*mass))
            continue
        a,b=box[i];c=(a+b)//2
        pending.append(box[:i]+[(a,c)]+box[i+1:])
        pending.append(box[:i]+[(c,b)]+box[i+1:])
    return tested,kept
