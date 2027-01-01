from itertools import permutations,combinations
from collections import defaultdict,Counter
from math import prod,factorial
from fractions import Fraction as Q
def arc(i,j):return int(j==i+1)+2*int(i==j+1)
def templates():
    d=defaultdict(set)
    for a in permutations(range(6),3):
        b=[i for i in range(6) if i not in a]
        kind=tuple(arc(i,j)for i,j in combinations(a,2))
        w=tuple(sorted(sum((3**t)*arc(i,j)for t,i in enumerate(a)) for j in b))
        d[kind].add(w)
    return d
def cases():
    for kind,t in templates().items():
        if kind[0]==2 or kind[1]==2 or kind[2]==2:continue
        print(kind,len(t),len(set(sum(t,()))),sorted(t))
if __name__=='__main__':cases()
def verify():
    T=templates()
    assert len(T)==13 and max(map(len,T.values()))<=24
    for k,h in T.items():
        if sum(map(bool,k))==2:
            assert len(h)==3
            V=set(sum(h,()))-{0}
            assert len(V)==2 and h=={(0,0,x)for x in V}|{tuple([0]+sorted(V))}
            continue
        assert all(len(set(w))==3 for w in h)
        v=sorted(set(sum(h,())))
        pairs={p for row in h for p in combinations(row,2)}
        assert not any(set(combinations(w,2))<=pairs for w in combinations(v,6))
        for w in combinations(v,5):
            if not set(combinations(w,2))<=pairs:continue
            F=h&set(combinations(w,3))
            P={p for row in F for p in combinations(row,2)}
            if len(P)<10:continue
            # K4^(3), plus a fifth vertex joined to a matching.
            assert sorted(sum(x in e for e in F) for x in w)==[2,4,4,4,4]
            z=next(x for x in w if sum(x in e for e in F)==2)
            assert set(combinations(sorted(set(w)-{z}),3))<=F
            assert len(set().union(*(set(e)for e in F if z in e)))==5
    print('PASS all fixed-triple incidence patterns')
if __name__=='__main__':verify()
