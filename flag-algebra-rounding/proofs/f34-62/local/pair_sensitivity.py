"""Upper bound the effect of a single incorrectly attached free vertex at a root pair."""
from model import *
from itertools import combinations_with_replacement
from root_profiles import position
def tables(case,i,j):
    valid={sum(1<<position(p[a],p[b]) for a,b in edges(case)) for p in permutations(range(6))}
    correct=template(case,i,j);assert correct>=0
    out=[]
    for h in range(6):
        for b0,b1 in product(range(2),repeat=2):
            given=(b0,b1)
            ideal=tuple(t if (t:=template(case,a,h))>=0 else given[v] for v,a in enumerate((i,j)))
            if ideal==given:continue
            for c3 in combinations_with_replacement(range(6),3):
                c=(h,)+c3+(i,j);n=tuple(c3.count(j) for j in range(6));mult=6//prod(factorial(v) for v in n)
                g=0;free=[]
                for u,v in PAIRS:
                    if (u,v) in ((0,4),(0,5),(4,5)):continue
                    t=template(case,c[u],c[v]);mask=1<<position(u,v)
                    if t==1:g+=mask
                    elif t<0:free.append(mask)
                opts=[g]
                for m in free:opts.extend([g|m for g in opts])
                def prefer(g,a,b):
                    g|=a<<position(0,4)|b<<position(0,5)
                    return (2*correct-1)*(int((g|(1<<14)) in valid)-int(g in valid))
                mx=max(0,max(prefer(g,*ideal)-prefer(g,*given) for g in opts))
                if mx:out.append([i,j,h,b0,b1,*n,mx*mult])
    return out
if __name__=='__main__':
    for case in (34,62):
        allrows=[]
        for i,j in [(0,1),(0,3),(0,4),(3,4),(3,3)]:
            out=tables(case,i,j);allrows.extend(out);t=Counter()
            for _,_,h,a,b,*tail in out:
                *n,v=tail;t[h,a,b]+=v*prod((Q(2 if k>=3 else 1,9)+Q(5,1000))**w for k,w in enumerate(n))
            print(case,i,j,'worst',round(float(max(t.values())),6))
        with (ROOT/f'local/F{case}-sensitivity.tsv').open('w') as dest:
            for row in allrows:print(*row,file=dest)
