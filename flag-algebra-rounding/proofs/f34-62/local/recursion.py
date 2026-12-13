"""Strict concavity on the mass box, rational root isolation and recursion checks."""
if not __debug__:raise RuntimeError('Enable assertions')
from fractions import Fraction as F
from itertools import combinations,product
from math import prod,comb,factorial
from collections import defaultdict,Counter
from decimal import Decimal,localcontext
import json
from model import ROOT,catalog,edges
def polynomial_hessian():
    # Full polynomial A + L sum a_i^6. L is enclosed rather than approximated.
    top=Counter()
    for i,j in combinations(range(3),2):
        for t in (i,j):
            n=[0,0,0,1,1,1];n[i]+=1;n[j]+=1;n[3+t]+=1
            top[tuple(n)]+=360
    for f in (34,62):
        _,z,_,mult,_=catalog(f);assert mult==360
        assert Counter({k:mult*v for k,v in z.items() if max(k)<6})==top
    return top
def calc():
    top=polynomial_hessian()
    radi=F(7,2000);L0=F(65031104299,10**12);L1=F(65031104300,10**12)
    r=(F(1,9),)*3+(F(2,9),)*3
    basis=[[1,1,1,-1,-1,-1],[1,-1,0,0,0,0],[1,1,-2,0,0,0],
           [0,0,0,1,-1,0],[0,0,0,1,1,-2]]
    # Center Taylor coefficients after transforming the Hessian to the tangent basis.
    # Group signed terms before taking widths, so cancellations survive exactly.
    def coefficients(direction,other,L):
        poly=Counter(top)
        for i in range(3):
            n=[0]*6;n[i]=6;poly[tuple(n)]=L
        der=Counter()
        for n,w in poly.items():
            for i,x in enumerate(direction):
                for j,y in enumerate(other):
                    a=x*y*n[i]*(n[j]-(j==i))
                    if not a:continue
                    m=list(n);m[i]-=1;m[j]-=1;der[tuple(m)]+=w*a
        out=Counter()
        for m,w in der.items():
            if w==0:continue
            for ex in product(*(range(v+1) for v in m)):
                out[ex]+=w*prod(comb(n,k)*v**(n-k) for n,k,v in zip(m,ex,r))
        return out
    zero=(0,)*6
    def enclosure(i,j):
        ends=[]
        for L in (L0,L1):
            a=coefficients(i,j,L);v=a.pop(zero,0);err=sum(abs(c)*radi**sum(k) for k,c in a.items())
            ends.extend([v-err,v+err])
        return min(ends),max(ends)
    # Rescale the three orthogonal imbalance directions to keep row sums small.
    from math import isqrt
    norms=[enclosure(d,d)[1] for d in basis]
    scales=[F(isqrt(int(F(10**8,1)/(-x))),10000) for x in norms]
    B=[[s*v for v in row] for s,row in zip(scales,basis)]
    E=[[enclosure(x,y) for y in B] for x in B]
    margins=[]
    for i in range(5):
        margins.append(-E[i][i][1]-sum(max(abs(a),abs(b)) for j,(a,b) in enumerate(E[i]) if j!=i))
    assert min(margins)>0,margins
    pol=lambda x:6*x**6-9*x+1
    l,h=F(1,9),F(112,1000);assert pol(l)>0>pol(h)
    for _ in range(110):
        mid=(l+h)/2
        if pol(mid)>0:l=mid
        else:h=mid
    one=F(1,3)
    lo=480*l*l*(one-h)**3;hi=480*h*h*(one-l)**3
    assert L0<lo<hi<L1 and h<r[0]+radi
    def dec(x):
        with localcontext() as ctx:ctx.prec=22;return str(Decimal(x.numerator)/Decimal(x.denominator))
    return dict(alpha_interval=[str(l),str(h)],value_interval=[str(lo),str(hi)],alpha=dec((l+h)/2),
                terminal=dec(one-(l+h)/2),value=dec((lo+hi)/2),unresolved_pair_factor=dec(3*l*h),
                tangent_basis=basis,basis_scaling=list(map(str,scales)),gershgorin_margins=list(map(str,margins)),
                least_margin=dec(min(margins)),mass_radius=str(radi),polynomial='6*x^6-9*x+1')
if __name__=='__main__':print(json.dumps(calc(),indent=2))
