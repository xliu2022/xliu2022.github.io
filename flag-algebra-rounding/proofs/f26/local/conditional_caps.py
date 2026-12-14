"""Cubic tensor Bernstein upper bounds for the conditional free-pair losses."""
import argparse,json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb,prod,ceil
from pathlib import Path
import numpy as np
from mass_bounds import sqrt_up
R=Path(__file__).resolve().parent
def build(ppm):
    tabs=defaultdict(lambda: defaultdict(lambda:[0,0]));e=Q(ppm,10**6);caps={}
    for line in (R/'F26-conditional.tsv').read_text().splitlines():
        a=list(map(int,line.split()));key=tuple(a[:3]);n=tuple(a[3:13]);k=a[13:23];v=a[-2:];d=3
        if n not in caps:
            z=sqrt_up(e*100*max(n)/3);err=10*sqrt_up(e*(sum(t*t for t in n)-Q(9,10)))+3*z*z+z**3
            caps[n]=10**6+ceil(10**6*err)
        w=caps[n]
        for p in product(*(range(t-h+1) for t,h in zip(n,k))):
            m=(-1)**sum(p)*prod(comb(t-h,i) for t,h,i in zip(n,k,p));exp=tuple(a+b for a,b in zip(k,p));out=tabs[key][exp];out[0]+=m*w*v[0];out[1]+=m*w*v[1]
    top=[0,0]
    for poly in tabs.values():
        A=np.zeros((4,)*10+(2,),dtype='int64')
        for k,v in poly.items():
            factor=27//prod(comb(3,n) for n in k);A[k]=[x*factor for x in v]
        assert max(sum(abs(v[k])*27 for v in poly.values()) for k in (0,1))*27 < 2**63
        for i in range(10):
            a=A.swapaxes(0,i);a[3]+=a[0]+3*(a[1]+a[2]);a[2]+=a[0]+2*a[1];a[1]+=a[0]
        for k in (0,1):top[k]=max(top[k],int(A[...,k].max()))
    return [str(Q(z,27*10**9)) for z in top]
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--ppm',nargs='+',type=int,default=[0,10,16,30,50,75,100,200,300,647]);a=p.parse_args();out={}
    for m in a.ppm:
        out[m]=build(m);print(m,[float(Q(z)) for z in out[m]],flush=True)
    if a.out:a.out.write_text(json.dumps(out,indent=2)+'\n')
