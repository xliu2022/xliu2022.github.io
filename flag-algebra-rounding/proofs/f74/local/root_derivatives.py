"""At uniform masses tabulate the actual signed gradient of the retyping inequality."""
from itertools import product
from collections import defaultdict
from math import comb,prod
from pathlib import Path
R=Path(__file__).resolve().parent
def build(f):
 out=defaultdict(lambda:[0]*6)
 for line in (R/f'F{f}-root.tsv').read_text().splitlines():
    a=list(map(int,line.split()));n,k=a[:9],a[9:18];w=a[19]
    if not w:continue
    vals=[w,abs(w),n[0]*w,n[1]*w,n[4]*w,0]
    for v in product(*(range(z-t+1) for z,t in zip(n,k))):
        m=(-1)**sum(v)*prod(comb(z-t,i) for z,t,i in zip(n,k,v))
        raw=out[tuple(i+j for i,j in zip(v,k))]
        for j in range(6):raw[j]+=m*vals[j]
 for h in range(3):
    with (R/f'F{f}-grad{h}.tsv').open('w') as fp:
        for k,v in sorted(out.items()):
            if v[2*h] or v[2*h+1]:print(*k,v[2*h],v[2*h+1],file=fp)
if __name__=='__main__':
 import sys
 build(int(sys.argv[1]))
