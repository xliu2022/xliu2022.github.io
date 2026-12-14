"""Mark the two six-vertex graphs, their unordered pair orbits, all rooted five-graphs and F45."""
from itertools import combinations,permutations
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,struct
P=[(i,i+1) for i in range(5)]
T=[(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(3,5)]
F=[(0,1),(0,2),(1,3),(2,3),(0,4),(1,5)]
B5=list(combinations(range(5),2))
def pos(i,j):
    a,b=sorted((i,j))
    return b*(b-1)//2+a
def mask(es,perm):
    return sum(1<<pos(perm[i],perm[j]) for i,j in es)
def rooted_types():
    out=bytearray([255])*(1024*5);types=[]
    for g in range(1024):
        for v in range(5):
            if out[g*5+v]!=255:continue
            k=len(types);types.append([g,v]);es=[(i,j) for i,j in B5 if g>>pos(i,j)&1]
            for p in permutations(range(5)):
                t=mask(es,p)*5+p[v];assert out[t] in (255,k);out[t]=k
    assert len(types)==90
    return types,out
def make(path):
    n=1<<15;hit=bytearray(n);kind=bytearray(n);roles=bytearray([255])*(n*15)
    for p in permutations(range(6)):hit[mask(F,p)]=1
    spec=[];aut=[];expected=[]
    for k,es in enumerate([P,T],1):
        code=mask(es,range(6));group=[p for p in permutations(range(6)) if mask(es,p)==code]
        remaining=set(combinations(range(6),2));omap={};orbits=[]
        while remaining:
            i,j=min(remaining);orbit={tuple(sorted((p[i],p[j]))) for p in group};remaining-=orbit
            oi=len(spec);orbits.append(oi)
            for pair in orbit:omap[pair]=oi
            spec.append(dict(shape=('P6','T')[k-1],pair=[i,j],edge=int((i,j) in es),size=len(orbit),members=sorted(orbit)))
        aut.append(len(group));expected.append(len(orbits))
        for p in permutations(range(6)):
            m=mask(es,p);assert kind[m] in (0,k);kind[m]=k
            for (i,j),o in omap.items():
                at=m*15+pos(p[i],p[j]);assert roles[at] in (255,o);roles[at]=o
    flags,rooted=rooted_types();assert expected==[9,15] and aut==[2,1]
    assert kind.count(1)==360 and kind.count(2)==720 and sum(hit)==360
    lut=bytes(hit+kind+roles+rooted);(path/'tables.bin').write_bytes(lut)
    return dict(orbits=spec,automorphisms=aut,six_unlabelled_pair_counts=expected,five_rooted_flags=flags,lut_sha256=hashlib.sha256(lut).hexdigest())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);print(json.dumps(make(p.parse_args().work),indent=2))
