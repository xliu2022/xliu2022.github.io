"""Rational extremal-family perturbation; all certificates in this file use fractions."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from fractions import Fraction as Q
from itertools import product
import json
def main():
    t=Q(166680963,10**9);z=Q(1,10**13);r=[Q(1,3),Q(1,6),Q(1,6),Q(1,3)]
    p=180*t*t*(Q(1,2)-t)**4/(1-2*t**6)
    h=(1-z)**6*p
    assert h>Q(61731041963,10**12)
    b=(1-z)*t;a=(1-z)*(Q(1,2)-t);x=[a+z/2,b,b,a+z/2]
    e=z*b;moment=z*b*b+2*b*(z/2)**2
    psi=e+sum((s-u)**2 for s,u in zip(x,r))
    assert psi<Q(1,10000) and moment>Q(3,500)*e
    def err(i,nbs):
        return sum((x[j]-nbs[j] if abs(i-j)==1 else nbs[j]) for j in range(4) if not(i==j and i in (1,2)))
    margin=[]
    for i in range(4):
        if i in (0,3):
            profiles=[[0]*4];profiles[0][1 if i==0 else 2]=b
        else:
            # Internal degree in a recursive cell is arbitrary; both endpoints suffice by linearity.
            profiles=[[a if (i,j) in ((1,0),(2,3)) else b if abs(i-j)==1 else b*s if j==i else 0 for j in range(4)] for s in (0,1)]
        if i in (0,3):profiles.append([0]*4)
        for v in profiles:
            delta=[err(j,v)+2*(x[j]-r[j])-err(i,v)-2*(x[i]-r[i]) for j in range(4) if i!=j]
            assert min(delta)>=0;margin.extend(delta)
    return dict(recursive_mass=str(t),isolate_mass=str(z),density=str(h),density_above_threshold=str(h-Q(61731041963,10**12)),cost=str(psi),error=str(e),moment_over_error=str(moment/e),moment_over_error_approx=float(moment/e),minimum_move_margin=str(min(margin)),isolated_root_F22_density=0)
if __name__=='__main__':print(json.dumps(main(),indent=2))
