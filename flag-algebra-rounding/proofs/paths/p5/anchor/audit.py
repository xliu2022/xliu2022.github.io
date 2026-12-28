"""An additional direct audit on selected graphs, without the Gram lookup tables."""
from functools import lru_cache
from itertools import combinations as choose,permutations as perms
from math import comb
from pathlib import Path
from fractions import Fraction as F
import json
if not __debug__:raise RuntimeError("Enable assertions")

def code(g,vertices):
    value=pos=0
    for k,x in enumerate(vertices):
        for y in vertices[:k]:
            i,j=sorted([x,y])
            value+=((g>>(j*(j-1)//2+i))&1)<<pos
            pos+=1
    return value

def flag(g,roots,other):
    return min(code(g,roots+a) for a in perms(other)) >> comb(len(roots),2)

@lru_cache(None)
def rank(t):
    r=tuple(range(t));u=tuple(range(t,(t+8)//2))
    b=comb(t,2)
    values=sorted({flag(g<<b,r,u) for g in range(1<<(comb(t+len(u),2)-b))})
    return {v:i for i,v in enumerate(values)}

def ispath(g,verts):
    graph={i:{j for j in verts if j!=i and code(g,(i,j))} for i in verts}
    if sorted(map(len,graph.values()))!=[1,1,2,2,2]:return False
    reached={verts[0]}
    for i in range(4):reached=reached.union(*(graph[x]for x in reached))
    return len(reached)==5

def direct(g,data):
    V=tuple(range(8))
    vectors={(t,c):m for t,c,m in data['certificates']['5']}
    U=F(0)
    for k in (0,2,4,6):
        r=rank(k)
        z=F(0)
        for subset in choose(V,k):
            order=[(code(g,p),p) for p in perms(subset)]
            c=min(order)[0]
            extras=tuple(a for a in V if a not in subset)
            rows=vectors[k,c]
            tot=count=0
            for a,p in order:
                if a!=c:continue
                for half in choose(extras,len(extras)//2):
                    rest=tuple(x for x in extras if x not in half)
                    X=rows[r[flag(g,p,half)]]
                    Y=rows[r[flag(g,p,rest)]]
                    tot+=sum(x*y for x,y in zip(X,Y))
                    count+=1
            z+=F(tot,count)
        U+=z/(comb(8,k)*10**24)
    root=(0,)
    ranks={v:i for i,v in enumerate(sorted({flag(w,root,(1,2,3)) for w in range(64)}))}
    mult=F(0)
    for x in V:
        for a in choose([i for i in V if i!=x],3):
            b=tuple(j for j in V if j not in a)
            t=F(data['root_coefficients'][ranks[flag(g,(x,),a)]],10**12)
            mult+=1+t
            if ispath(g,b):U+=(1+t)/280
    return U,mult/280

def audit(graphs,scores,scale,sample):
    data=json.loads(Path(__file__).with_name('bounds8.json').read_text())
    for i in sorted(set(sample)):
        a,b=direct(graphs[i],data)
        assert (a*scale,b*scale)==scores[i]
        print('Direct flag audit passed on graph mask',graphs[i])
