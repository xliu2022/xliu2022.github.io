"""The labelled Petersen base, induced six-point sets, and the recursion polynomial."""
from itertools import combinations,permutations
from math import prod
from fractions import Fraction as Q
labels=[sum(1<<i for i in pair) for pair in combinations(range(5),2)]
E={26:['01','02','05','13','45'],47:['02','03','04','13','15','45']}
def graph_id(edges):
    target=sum(1<<(j*(j-1)//2+i) for i,j in (map(int,s) for s in edges))
    out=set()
    for p in permutations(range(6)):
        z=0
        for j in range(1,6):
            for i in range(j):
                if target>>(j*(j-1)//2+i)&1:
                    a,b=sorted((p[i],p[j]));z|=1<<(b*(b-1)//2+a)
        out.add(z)
    return out
def good(f):
    iso=graph_id(E[f])
    return [S for S in combinations(range(10),6) if sum(int(not labels[S[j]]&labels[S[i]])<<(j*(j-1)//2+i) for i,j in combinations(range(6),2)) in iso]
if __name__=='__main__':
    from pathlib import Path
    for f in E:
        rows=good(f);assert len(rows)==60
        (Path(__file__).parent/f'F{f}-sets.txt').write_text(''.join(' '.join(map(str,s))+'\n' for s in rows))
