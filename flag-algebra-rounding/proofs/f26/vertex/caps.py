"""Exact tensor Bernstein bounds for the marked-pair cubic charge."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, prod
from pathlib import Path
import argparse, json, sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'local'))
from root_polynomials import upper_sqrt


def build(ppm):
    s=F(ppm,10**6)
    weight={}
    tables=defaultdict(lambda:defaultdict(lambda:[0]*4))
    for line in (HERE/'charges.tsv').read_text().splitlines():
        a,b,*rest=map(int,line.split())
        colors=rest[:3];mask=rest[3];charge=rest[4:]
        n=tuple(colors.count(i) for i in range(10))
        k=tuple(sum(mask>>(j+2)&1 for j,c in enumerate(colors) if c==i) for i in range(10))
        if n not in weight:
            z=upper_sqrt(s*100*max(n)/3)
            pen=10*upper_sqrt(s*(sum(v*v for v in n)-F(9,10)))+3*z*z+z**3
            weight[n]=10**6+ceil(10**6*pen)
        dst=tables[a,b,mask&3]
        for v in product(*(range(m-h+1) for m,h in zip(n,k))):
            coef=(-1)**sum(v)*prod(comb(m-h,u) for m,h,u in zip(n,k,v))*weight[n]
            row=dst[tuple(x+y for x,y in zip(k,v))]
            for i in range(4):row[i]+=coef*charge[i]
    maxs=np.zeros(4,dtype=np.int64)
    for poly in tables.values():
        A=np.zeros((4,)*10+(4,),dtype=np.int64)
        for k,values in poly.items():
            scale=27//prod(comb(3,u) for u in k)
            A[k]=[x*scale for x in values]
        assert max(sum(abs(v[j])*27 for v in poly.values()) for j in range(4))<2**63//27
        for i in range(10):
            v=A.swapaxes(0,i)
            v[3]+=v[0]+3*(v[1]+v[2]);v[2]+=v[0]+2*v[1];v[1]+=v[0]
        maxs=np.maximum(maxs,np.max(A,axis=tuple(range(10))))
    return [str(F(int(n),27*60*10**9)) for n in maxs]


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('ppm',nargs='+',type=int)
    opts=parser.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=min(16,len(opts.ppm))) as pool:
        rows=dict(zip(opts.ppm,pool.map(build,opts.ppm)))
    for s,z in rows.items():print(s,[float(F(v)) for v in z],flush=True)
    (HERE/'caps.json').write_text(json.dumps(rows,indent=2)+'\n')
