"""Independent count of the lower bounds and both 8-point supports."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import gzip
if not __debug__:raise RuntimeError('Assertions must be enabled')

def connected_parts(a,s,adjacent):
    remaining=set(s)
    while remaining:
        reached={remaining.pop()}
        while True:
            add={v for v in remaining if any((u in a[v])==adjacent for u in reached)}
            if not add:break
            reached|=add;remaining-=add
        yield reached

def code(a,s):
    # Canonical decomposition of a cograph by disjoint union or join.
    if len(s)==1:return 'x'
    if not s:return ''
    for label,edge in (('U',True),('J',False)):
        parts=list(connected_parts(a,s,edge))
        if len(parts)>1:
            children=[code(a,b) for b in parts]
            if None in children:return None
            return label+'('+''.join(sorted(children))+')'
    return None

def template(i,j):
    if i//10!=j//10:return False
    return i//5!=j//5 or i==j
def degree(v):
    return sorted(sum(template(x,y) for y in v)-1 for x in v)
def copies(groups,k):
    hit=Counter();total=Counter()
    for v in combinations_with_replacement(range(5*groups),k):
        pattern=tuple(sum(x//5==i for x in v) for i in range(groups))
        coef=factorial(k)//prod(factorial(y) for y in Counter(v).values())
        total[pattern]+=coef
        if degree(v)==[0]*(k-5)+[1,1,2,2,4]: hit[pattern]+=coef
    assert sum(total.values())==(5*groups)**k
    return hit
def bounds():
    # Every coefficient is obtained by direct enumeration, with no template decomposition.
    h=copies(2,5);assert h=={(1,4):9000,(4,1):9000}
    assert not copies(2,6)
    f=copies(4,6)
    assert f=={tuple(x):270000 for i in (0,2) for j in (0,1) for a,b in [(1,4),(4,1)]
               for x in [[a if k==i else b if k==i+1 else 1 if k==(2-i+j) else 0 for k in range(4)]]}
    v=Q(1,6);B=Q(9000,5**5)*v*(1-3*v);assert B==Q(6,25)
    # w=(4-sqrt(10))/6. Use 6*w^2=8*w-1.
    assert Q(270000,5**6)*v*(1-3*v)==6*B
    # Evaluate 6B*w*(1-4w+2w^2) in Q[sqrt(10)].
    def mul(x,y):
        a,b=x;c,d=y
        return a*c+10*b*d,a*d+b*c
    w=(Q(4,6),-Q(1,6));w2=mul(w,w)
    root=tuple(x-8*y+6*z for x,y,z in zip((1,0),w,w2));assert root==(0,0)
    kernel=tuple(a-4*b+2*c for a,b,c in zip((1,0),w,w2))
    assert tuple(6*B*x for x in mul(w,kernel))==(-Q(56,75),Q(20,75))
    print('Lower bounds checked by multiset enumeration in Q and Q[sqrt(10)].')
def partitions(n,cap=8,slots=5):
    if n==0:yield ();return
    if slots:
        for x in range(1,min(n,cap)+1):
            for p in partitions(n-x,x,slots-1):yield (x,)+p
def shapes(n):
    for i in range(n+1):
        for a in partitions(i):
            for b in partitions(n-i):
                yield (a,b)
def by_construction(parts):
    v=[5*i+j for i,p in enumerate(parts) for j,x in enumerate(p) for _ in range(x)]
    a=[{j for j,y in enumerate(v) if i!=j and template(x,y)} for i,x in enumerate(v)]
    return code(a,range(8))
def supports():
    U={by_construction(p) for p in shapes(8)}
    V={by_construction(p+q) for n in range(5) for p in shapes(n) for q in shapes(8-n)}
    assert None not in V and U<=V and (len(U),len(V))==(83,236)
    home=Path(__file__).resolve().parent
    lines=gzip.decompress((home/'five/slacks.txt.gz').read_bytes()).splitlines()
    for (path,found) in [('five',U),('six',V)]:
        if path=='six':
            sel=set((home/'six/tight.g6').read_bytes().splitlines())
        else:sel={g for g,num in map(bytes.split,lines) if int(num)==0}
        def host(g):
            a=[set() for _ in range(8)]
            for k,(u,v) in enumerate((u,v) for v in range(8) for u in range(v)):
                if (g[k//6+1]-63)&(32>>(k%6)):a[u].add(v);a[v].add(u)
            return code(a,range(8))
        assert len(sel)==len(found) and {host(g) for g in sel}==found
    print('Independent integer partitions give the same 83 and 236 tight hosts.')
if __name__=='__main__':
    bounds();supports()
