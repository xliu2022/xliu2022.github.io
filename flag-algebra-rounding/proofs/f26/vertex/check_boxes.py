"""Independent product-Bernstein verification of the mass boxes."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from pathlib import Path
from functools import lru_cache
from math import prod
import json
from class_sizes import coordinates,HERE

def audit(file):
    record=json.loads(file.read_text());m=record['mass_ppm'];e=record['error_ppm'];nodes=0
    neg,pos=coordinates(m,F(e,10**6));grid=record['grid'];scale=10000
    assert grid==sorted(set(grid)) and grid[0]<=-10*scale*neg and grid[-1]>=10*scale*pos
    assert neg*10**6<=record['negative_ppm'] and pos*10**6<=record['positive_ppm']
    s=F(m,10**6)
    for shape,(lower,upper,_) in record['shape_bounds'].items():
        n=tuple(map(int,shape.split(',')));d=len(n)
        @lru_cache(None)
        def one(deg,a,b,k,P):
            return (P+a)**(deg-k)*(P+b)**k,(deg-k)*a+k*b
        def branch(bounds,P,level):
            nonlocal nodes
            nodes+=1
            sums=[sum(row[i] for row in bounds) for i in (0,1)]
            if sums[0]*scale>-(10-d)*grid[0]*P or sums[1]*scale<-(10-d)*grid[-1]*P:return
            norm=sum(max(a,-b,0)**2 for a,b in bounds)
            if (norm*(10-d)+max(sums[0],-sums[1],0)**2)*s.denominator>100*s.numerator*P**2*(10-d):return
            Z=P**5;U=upper*Z//10**6;L=-((-lower*Z)//10**6)
            good=True
            vecs=[[one(p,a,b,k,P) for k in range(p+1)] for (a,b),p in zip(bounds,n)]
            for v in product(*vecs):
                x=prod(t[0] for t in v)-Z-P**4*sum(t[1] for t in v)
                if not L<=x<=U:good=False;break
            if good:return
            assert level<15,(file,shape,bounds)
            j=max(range(d),key=lambda i:(n[i]>1,bounds[i][1]-bounds[i][0]))
            a,b=bounds[j];child=[(2*x,2*y) for x,y in bounds]
            for at in ((2*a,a+b),(a+b,2*b)):
                child[j]=at;branch(child,2*P,level+1)
        # Cells interchangeable among positions of equal multiplicity.
        start=0;choices=[]
        while start<d:
            end=start+1
            while end<d and n[start]==n[end]:end+=1
            choices.append(combinations_with_replacement(range(len(grid)-1),end-start));start=end
        for p in product(*choices):
            codes=sum(p,())
            branch([(grid[j],grid[j+1]) for j in codes],scale,0)
        one.cache_clear()
    print('PASS product-Bernstein mass remainder',file.name,nodes,flush=True)
if __name__=='__main__':
    import sys
    from concurrent.futures import ProcessPoolExecutor
    files=[Path(s) for s in sys.argv[1:]] or sorted(HERE.glob('rem*e*.json'))
    with ProcessPoolExecutor(min(8,len(files))) as ex:list(ex.map(audit,files))
