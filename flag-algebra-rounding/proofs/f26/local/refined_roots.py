"""Power polynomials for Maclaurin tail bounds and signed derivatives of U,J."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb,prod,ceil
from pathlib import Path
import argparse
from root_polynomials import upper_sqrt
HERE=Path(__file__).resolve().parent
def write(folder,ppm):
    s=Q(ppm,10**6);r=upper_sqrt(s)
    terms=defaultdict(lambda:[0]*14)
    for line in (HERE/'F26-root.tsv').read_text().splitlines():
        row=list(map(int,line.split()));n=row[:10];k=row[10:20];u,j=row[20:22];h=max(n)
        if not(u or j):continue
        a=upper_sqrt(Q(100)*s*h/5)
        rem=sum(comb(5,t)*a**t for t in range(2,6))
        err=min((1+10*r)**5-1,10*upper_sqrt(s*(sum(x*x for x in n)-Q(5,2)))+rem)
        z=ceil(err*10**6);reps=(0,1,7)
        vals=[u*(10**6+z),j*(10**6-z if j>0 else 10**6+z),j,abs(j)*h, j*n[0],j*n[1],j*n[7],0,u,abs(u)*h,u*n[0],u*n[1],u*n[7],0]
        for v in product(*(range(z-t+1) for z,t in zip(n,k))):
            sign=(-1)**sum(v)*prod(comb(z-t,i) for z,t,i in zip(n,k,v))
            rec=terms[tuple(i+t for i,t in zip(v,k))]
            for h,w in enumerate(vals):rec[h]+=sign*w
    folder.mkdir(parents=True,exist_ok=True)
    for c in range(0,14,2):
        target=folder/('root%s.tsv'%ppm if c==0 else f'd{c//2-1}.tsv')
        if c and target.exists():continue
        with target.open('w') as f:
            for k,v in sorted(terms.items()):
                if v[c] or v[c+1]:print(*k,*v[c:c+2],file=f)
        assert max(sum(abs(v[j]) for v in terms.values()) for j in (c,c+1))*3125*32<2**63
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('ppm',type=int);a=p.parse_args();write(a.folder,a.ppm)
