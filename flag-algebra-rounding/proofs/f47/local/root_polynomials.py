"""Two root polynomials in the ten Petersen classes. Coefficients use a rational mass envelope."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import comb,isqrt,prod
from pathlib import Path
import argparse
R=Path(__file__).resolve().parent
def upper_sqrt(x,den=10**9):
    k=isqrt(x.numerator*den*den//x.denominator)
    return Q(k+(k*k*x.denominator<x.numerator*den*den),den)
def build(f,mass_ppm,file):
    eta=Q(mass_ppm,10**6);s=upper_sqrt(eta);out=defaultdict(lambda:[0,0]);scale=10**6
    for line in (R/f'F{f}-root.tsv').read_text().splitlines():
        u=list(map(int,line.split()));n,k=u[:10],u[10:20];a,b=u[20:22];assert sum(n)==5
        if not (a or b):continue
        # sum y_i=0. First-order term is bounded by the projected gradient norm.
        linear=10*upper_sqrt(eta*(sum(j*j for j in n)-Q(25,10)))
        remainder=(1+10*s)**5-1-50*s
        err=min((1+10*s)**5-1,linear+remainder)
        escale=-((-err*scale)//1)
        factors=[a*(scale+escale),b*(scale-escale if b>0 else scale+escale)]
        for v in product(*(range(h-t+1) for h,t in zip(n,k))):
            m=(-1)**sum(v)*prod(comb(h-t,i) for h,t,i in zip(n,k,v))
            t=out[tuple(i+j for i,j in zip(v,k))]
            for j in range(2):t[j]+=m*factors[j]
    with file.open('w') as fp:
        for k,v in sorted(out.items()):
            if any(v):print(*k,*v,file=fp)
    # Uniform bound for all grid evaluations and polarization intermediates.
    assert max(sum(abs(v[j]) for v in out.values()) for j in (0,1))*3125*32<2**63
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('case',type=int);p.add_argument('mass_ppm',type=int);p.add_argument('out',type=Path)
    a=p.parse_args();build(a.case,a.mass_ppm,a.out)
