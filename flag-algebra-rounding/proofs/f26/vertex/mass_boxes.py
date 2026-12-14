"""Certified Taylor remainders for each of the seven occupancy patterns."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import ceil,comb,prod
from pathlib import Path
from collections import defaultdict
import argparse,json,subprocess,os
from class_sizes import coordinates,HERE

SCALE=10000

def remainder(n,points,s):
    k=len(n);base=SCALE**5
    @lru_cache(None)
    def value(t):
        return prod((SCALE+h)**p for h,p in zip(t,n))-base-SCALE**4*sum(h*p for h,p in zip(t,n))
    mask=[tuple(i>>j&1 for j in range(k)) for i in range(2**k)]
    top=bottom=0;cells=0;den=s.denominator;nom=s.numerator
    def visit(prefix):
        nonlocal top,bottom,cells
        i=len(prefix)
        if i<k:
            left=prefix[-1] if i and n[i]==n[i-1] else 0
            for j in range(left,len(points)-1):visit(prefix+(j,))
            return
        left=[points[j] for j in prefix];right=[points[j+1] for j in prefix]
        sl,sr=sum(left),sum(right);free=10-k
        if sl> -free*points[0] or sr< -free*points[-1]:return
        def distance(a,b):return max(a,-b,0)
        md=sum(distance(a,b)**2 for a,b in zip(left,right))
        if (md*free+distance(sl,sr)**2)*den>100*nom*SCALE**2*free:return
        corners=[value(tuple(points[j+bit] for j,bit in zip(prefix,m))) for m in mask]
        loss=((SCALE+points[-1])**3*sum(p*(p-1)*(b-a)**2 for p,a,b in zip(n,left,right))+7)//8
        top=max(top,max(corners));bottom=min(bottom,min(corners)-loss);cells+=1
    visit(())
    return [bottom*10**6//base,ceil(F(top*10**6,base)),cells]


def build(job,args):
    m,e=map(int,job.split(','));s=F(m,10**6)
    neg,pos=coordinates(m,F(e,10**6))
    # y is a mass variation. Each grid coordinate is 10y.
    low=-ceil(10*SCALE*neg);high=ceil(10*SCALE*pos)
    grid=sorted({low+(high-low)*j//args.steps for j in range(args.steps+1)}|{0})
    if len(grid)==1:grid.append(1)
    rows=[tuple(map(int,line.split())) for line in (HERE.parent/'local/F26-root.tsv').read_text().splitlines()]
    shapes=sorted({tuple(sorted((a for a in r[:10] if a),reverse=True)) for r in rows})
    bound={p:remainder(p,grid,s) for p in shapes}
    poly=defaultdict(lambda:[0,0])
    for r in rows:
        n,k=r[:10],r[10:20];u,j=r[20:22]
        if not (u or j):continue
        lo,hi,_=bound[tuple(sorted((v for v in n if v),reverse=True))]
        a=u*(10**6+hi);b=j*(10**6+(lo if j>=0 else hi))
        for vv in product(*(range(z-h+1) for z,h in zip(n,k))):
            c=(-1)**sum(vv)*prod(comb(z-h,t) for z,h,t in zip(n,k,vv))
            v=poly[tuple(h+t for h,t in zip(k,vv))];v[0]+=a*c;v[1]+=b*c
    args.out.mkdir(exist_ok=True,parents=True);stem=f'rem{m}e{e}'
    table=args.out/(stem+'.tsv')
    with table.open('w') as f:
        for k,v in sorted(poly.items()):
            if any(v):print(*k,*v,file=f)
    assert max(sum(abs(v[j]) for v in poly.values()) for j in range(2))*3125*32<2**63
    res=dict(mass_ppm=m,error_ppm=e,steps=args.steps,negative_ppm=ceil(neg*10**6),positive_ppm=ceil(pos*10**6),
             shape_bounds={','.join(map(str,k)):v for k,v in bound.items()},grid=grid)
    dest=getattr(args,'records',None) or HERE
    (dest/(stem+'.json')).write_text(json.dumps(res,indent=2)+'\n')
    if args.bin:
        subprocess.run([args.bin,table,str(args.out/(stem+'-'))],check=True,stdout=subprocess.DEVNULL,
                       env=dict(os.environ,OMP_NUM_THREADS=str(args.threads)))
    print(stem,res['negative_ppm'],res['positive_ppm'],bound[(1,1,1,1,1)],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True);p.add_argument('--bin',type=Path,required=True)
    p.add_argument('--steps',type=int,default=14);p.add_argument('--threads',type=int,default=4)
    p.add_argument('--parallel',type=int,default=5);p.add_argument('jobs',nargs='+');a=p.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    from itertools import repeat
    with ProcessPoolExecutor(a.parallel) as ex:list(ex.map(build,a.jobs,repeat(a)))
