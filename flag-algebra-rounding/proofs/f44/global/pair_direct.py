"""Independent direct enumeration. Extend each labelled target one old vertex
at a time, without generating top partitions. Never tests the forced root edge.
Uses the signed-grid representation of T, not triples of [6]."""
from functools import cache
from fractions import Fraction as Q
from itertools import permutations,combinations
from path20 import adjacent, V
assert __debug__
A=[[int(adjacent(i,j)) for j in V] for i in V]
def bit(i,j):
    if i>j:i,j=j,i
    return 1<<(j*(j-1)//2+i)
@cache
def nexts(code,labels):
    return tuple(a for a in V if all(a==b or A[a][b]==(code>>j&1) for j,b in enumerate(labels)))
@cache
def event(n,g,second=None):
    if n<=1:return Q(1)
    roots=(18,) if second is None else (18,second)
    # For an ordinary probability only one first letter is fixed by transitivity.
    # For a gain both first letters are fixed, edge never tested.
    allseq=20**(n-len(roots))
    count=0; other=Q(0)
    def go(labels):
        nonlocal count,other
        m=len(labels)
        if m<n:
            for i in nexts((g>>(m*(m-1)//2))&((1<<m)-1),labels):
                go(labels+(i,))
            return
        k=len(set(labels))
        if k==1:return
        if k==n:
            count+=1;return
        w=Q(1)
        for a in set(labels):
            if labels.count(a)==1:continue
            group=[j for j in range(n) if labels[j]==a]
            sub=sum(bit(i,j) for i,j in combinations(range(len(group)),2) if g & bit(group[i],group[j]))
            w*=event(len(group),sub)
        other+=w
    go(roots)
    return (other+count)/(allseq-(len(roots)==1))
def graphs(n):
    out=set()
    for p in permutations(range(n)):
        path=sum(bit(a,b) for a,b in zip(p[:4],p[1:5]))
        if n==6:path+=sum(bit(a,p[5]) for a in p[:5])
        out.add(path)
    return out
tests=[(19,Q(307338084,2526684125),Q()),(9,Q(47829423,1010673650),Q(-4280421,2021347300)),(0,Q(3,125),Q(274329,38095000))]
for b,x,y in tests:
    for n,goal in [(5,x),(6,y)]:
        targets=graphs(n)
        assert len(targets)==(60 if n==5 else 360)
        yes=sum(event(n,g,b) for g in targets if (g&1)==A[18][b])
        no=sum(event(n,g,b) for g in targets if (g&1)!=A[18][b])
        print('direct',b,n,yes,no,yes-no,flush=True)
        assert yes-no==goal
print('all six direct counts PASS')
