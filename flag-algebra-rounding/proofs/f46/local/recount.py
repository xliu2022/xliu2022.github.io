"""Independent label-first verification of all five-extension costs."""
from itertools import combinations as C
from collections import defaultdict,Counter
import sys,os
sys.path.insert(0,os.environ['R']+'/src')
from patterns import A,edge
P=[frozenset((a,b))for b in range(8)for a in range(b)]
def contact(i,j):return int(i!=j and bool(P[i]&P[j]))
adj=[sum(contact(i,j)<<j for j in range(28))for i in range(28)]
def types(sizes):
    # Order the cells by their multiplicity. From the target, recover all
    # compatible inter-cell edge vectors and singleton relations to the root.
    groups=[list(range(sum(sizes[:i]),sum(sizes[:i+1])))for i in range(len(sizes))]
    out=defaultdict(set)
    for g in A:
        inter=[{edge(g,a,b) for a in u for b in v}for u,v in C(groups,2)]
        if not all(len(t)==1 for t in inter):continue
        links=[tuple(edge(g,a,5)for a in u)for u in groups]
        assert all(len(set(r))==2 for r in links if len(r)>1)
        t=edge(g,0,1) if sizes==(2,1,1,1) else 2
        q=tuple(r[0]for r in links if len(r)==1)
        out[tuple(next(iter(a))for a in inter)].add((q,t))
    return out
def rows(n):
    for size,val in [((1,1,1,1,1),0),((2,1,1,1),96),((3,1,1),24),((2,2,1),12),((3,2),6),((4,1),16)]:
        spec=types(size)
        s=size.count(1)
        pairs=len(size)-s
        for u in (range(n) if pairs else [-1]):
            for v in ([j for j in range(n)if j!=u] if pairs==2 else [-1]):
                cell=[a for a in (u,v)if a>=0]
                for t in C([i for i in range(n)if i not in cell],s):
                    key=tuple(contact(i,j) for i,j in C(cell+list(t),2))
                    for q,ty in spec.get(key,()):
                        mask=sum(1<<j for j in t)
                        bits=sum(b<<j for b,j in zip(q,t))
                        if u!=-1:yield u,mask,bits,val,ty,v
                        else:
                            hit=sum(1<<i for i in range(n)if i not in t and (adj[i]&mask)==bits)
                            yield -1,mask,bits,hit,0,-1
if __name__=="__main__":
    found=Counter(tuple(map(int,r.split()))for r in open(sys.argv[1]))
    ref=Counter(rows(28));diff=found-ref;miss=ref-found
    assert not diff and not miss,(len(diff),len(miss),list(diff)[:1],list(miss)[:1])
    print('Independent patterns from labelled F',len(ref),'costs with multiplicity',sum(ref.values()),flush=True)
