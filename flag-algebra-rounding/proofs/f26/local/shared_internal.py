"""Group the same internal pair over different choices of the other three free points."""
from collections import defaultdict
from itertools import combinations,product,permutations
from math import factorial,comb,prod
from pathlib import Path
import argparse
here=Path(__file__).resolve().parent
labels=(3,5,9,17,6,10,18,12,20,24)
def wire(i,j):
    i,j=sorted((i,j));return 1<<(j*(j-1)//2+i)
def solve(outdir):
    es=((0,1),(0,2),(0,5),(1,3),(4,5));target={sum(wire(p[i],p[j]) for i,j in es) for p in permutations(range(6))}
    buckets=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for duplicate in (0,1,7):
        for triple in combinations(set(range(10))-{duplicate},3):
            cols=(duplicate,duplicate,*triple);edge=sum(wire(i,j) for i,j in combinations(range(5),2) if not(labels[cols[i]]&labels[cols[j]]))
            for bits in range(32):
                if bits&3==1:continue
                n=tuple(cols.count(i) for i in range(10));k=tuple(sum((bits>>a)&1 for a,c in enumerate(cols) if c==i) for i in range(10))
                w=factorial(5)//prod(factorial(v)*factorial(z-v) for z,v in zip(n,k))
                before=[int((edge|b|(bits<<10)) in target) for b in (0,1)]
                rep=sum(((bits>>a&1) if c==0 else int(not(labels[c]&labels[0])))<<a for a,c in enumerate(cols))
                dj=[int((edge|b|(rep<<10)) in target)-before[b] for b in (0,1)]
                for channel,values in [('j',[v-min(dj) for v in dj]),('u',[max(before)-v for v in before])]:
                    if channel=='u' and duplicate!=0:continue
                    if not any(values):continue
                    dst=buckets[(channel,duplicate,k[duplicate])][n,k];dst[0]+=values[0]*w;dst[1]+=values[1]*w
    outdir.mkdir(parents=True,exist_ok=True)
    for channel,rep in [('u',0),('j',0),('j',1),('j',7)]:
        for a in range(3):
            group=buckets[channel,rep,a];power=defaultdict(lambda:[0,0])
            for (n,k),(b,c) in group.items():
                for v in product(*(range(z-t+1) for z,t in zip(n,k))):
                    w=(-1)**sum(v)*prod(comb(z-t,i) for z,t,i in zip(n,k,v));t=power[tuple(i+t for i,t in zip(v,k))];t[0]+=w*b;t[1]+=w*c
            with (outdir/f'{channel}{rep}b{a}.tsv').open('w') as f:
                for k,v in sorted(power.items()):
                    if any(v):print(*k,*v,file=f)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('dir',type=Path);solve(p.parse_args().dir)
