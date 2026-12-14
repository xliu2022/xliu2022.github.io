"""Keep the same internal graph when testing a standard replacement of the root."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter
from math import factorial,prod
import json
ROOT=Path(__file__).resolve().parents[1]
def bit(i,j):return 1<<(max(i,j)*(max(i,j)-1)//2+min(i,j))
def rel(i,j):return -1 if i==j else int(i<5 and j<5 and (i-j)%5 in (1,4))
def target(bits,n):
    deg=[sum(bool(bits&bit(i,j)) for j in range(n) if j!=i) for i in range(n)]
    return sorted(deg)==([0] if n==6 else [])+[2]*5 # 5 vertices of degree 2 must span one C5

def root(m,n):
    hits=[target(g,n) for g in range(1<<(n*(n-1)//2))];t=n-1;old={};signed=[];boolean=Counter();poly=Counter();distinct=Counter()
    for c in combinations_with_replacement(range(m),t):
        counts=tuple(c.count(i) for i in range(m));mult=factorial(t)//prod(factorial(s) for s in counts)
        fixed=sum(bit(i,j) for j in range(t) for i in range(j) if rel(c[i],c[j])==1)
        ins=[bit(i,j) for j in range(t) for i in range(j) if c[i]==c[j]];gs=[fixed]
        for b in ins:gs += [v|b for v in gs]
        free=t*(t-1)//2;full=(1<<len(gs))-1
        truths=[sum(1<<j for j,g in enumerate(gs) if hits[g|(h<<free)]) for h in range(1<<t)]
        if max(counts)==1:old[c]={v for v,h in enumerate(truths) if h}
        grouped={}
        for h,truth in enumerate(truths):
            k=tuple(sum(h>>j&1 for j in range(t) if c[j]==i) for i in range(m));key=k+tuple(a-b for a,b in zip(counts,k));v=mult*truth.bit_count()
            if v:
                poly[key]+=v
                if max(counts)==1:distinct[key]+=v
            comp=[]
            for i in range(m):
                rep=sum(((h>>j&1) if x==i else rel(i,x))<<j for j,x in enumerate(c));new=truths[rep]
                comp.append(-1 if truth&~new else int(new==full and not truth))
            vals=(int(bool(truth)),*comp)
            if k in grouped:assert grouped[k][0]==vals;grouped[k][1]+=mult
            else:grouped[k]=[vals,mult]
        for k,(v,weight) in sorted(grouped.items()):
            if any(v):signed.append((*counts,*k,weight,*v))
    for h in range(1<<m):
        d=min(sum((h>>j&1)!=rel(j,i) for j in range(m) if j!=i) for i in range(m));x=sum(sum(((h>>col&1)<<j) for j,col in enumerate(c)) in yes for c,yes in old.items());boolean[d,x]+=1
    return poly,distinct,boolean,signed

def verify():
    data=json.loads((ROOT/'guidance/f29_data.json').read_text());rows={}
    for m in (5,6):
        for n in (5,6):
            key=f'{m}parts_{n}vertices';p,d,h,ts=root(m,n);orig=data['root_upper_polynomials'][key]['terms']
            assert {a:(p[a],d[a]) for a in p}=={tuple(v['neighbor_exponents']+v['nonneighbor_exponents']):(v['coefficient'],v['distinct_coefficient']) for v in orig}
            assert dict(h)=={(v['distance'],v['distinct_completions']):v['profiles'] for v in data['root_boolean_checks'][key]}
            if m==n==6:
                with (ROOT/'checks/roots.tsv').open('w') as f:
                    for row in ts:print(*row,file=f)
            rows[key]=len(p)
    print('PASS independent polynomial and all binary roots on both templates',rows)
if __name__=='__main__':verify()
