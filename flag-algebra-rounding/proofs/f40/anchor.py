from support import pullback
from pathlib import Path
from itertools import combinations
def stats(s):
 def edge(i,j):
    a,b=sorted((i,j));p=b*(b-1)//2+a
    return (ord(s[1+p//6])-63)>>(5-p%6)&1
 C=Z=E=0
 for h in combinations(range(8),5):
    links={i:frozenset(j for j in h if j!=i and edge(i,j)) for i in h}
    if not all(len(t)==2 for t in links.values()):continue
    C+=3
    codes={v|({i} if side else set()):(i,side) for i,v in links.items() for side in (0,1)}
    assert len(codes)==10
    y=[(j,codes.get(frozenset(i for i in h if edge(i,j)))) for j in range(8) if j not in h]
    Z+=sum(v is None for j,v in y)
    for (a,p),(b,q) in combinations(y,2):
       if p is not None and q is not None:E+=int(edge(a,b)!=(p==q or p[0] in links[q[0]]))
 return 168*int(not pullback(s)),C,Z,E,2*Z+E
