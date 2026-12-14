"""Occupancy-dependent rational bounds on products of class masses."""
from fractions import Fraction as F
from math import ceil,comb
from pathlib import Path
from costs import sqrtup
import sys

def bounds(n,s):
    k=sum(n);h=max(n);r=sqrtup(36*h*s/k);lin=6*sqrtup(s*(sum(q*q for q in n)-F(k*k,6)));hi=1+lin+sum(comb(k,j)*r**j for j in range(2,k+1));lo=1-lin-(18*h*s if k>=2 else 0)-sum(comb(k,j)*r**j for j in range(3,k+1));return lo/6**k,hi/6**k

def write(ppm,out):
    s=F(ppm,10**6);rows=sorted({tuple(map(int,r.split()[:6])) for r in (Path(__file__).parent/'roots.tsv').read_text().splitlines()});scale=6000**5
    with out.open('w') as f:
        for n in rows:
            lo,hi=bounds(n,s);print(*n,int(max(F(0),lo)*scale),ceil(hi*scale),file=f)
if __name__=='__main__':write(int(sys.argv[1]),Path(sys.argv[2]))
