"""Exact pair and adjacent error bounds. Enumerate color strings in the path order."""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter, defaultdict
from math import factorial as fac,prod
def typ(i,j):
    return int(j==i+1)+2*int(i==j+1)
def arc(i,j):
    return int(j==(i+1)%6)+2*int(i==(j+1)%6)
def tables():
    pair=defaultdict(set);triple=defaultdict(set)
    for w in product(range(6),repeat=5):
        if 0 not in w:continue
        bad={(i,j) for i,j in combinations(range(5),2) if w[i]!=w[j] and typ(i,j)!=arc(w[i],w[j])}
        for x in range(5):
            if w[x]:continue
            for y in range(5):
                j=w[y]; r=typ(x,y); xy=tuple(sorted((x,y)))
                if j==0 or xy not in bad:continue
                if len(bad)==1:
                    pair[j,r].add(tuple(sorted((c,typ(x if c==0 else y,i) if c in (0,j)else 0)for i,c in enumerate(w)if i not in (x,y))))
                elif len(bad)<=3:
                    for z in range(5):
                        if z in (x,y) or any(i not in (x,y,z)for a in bad for i in a):continue
                        triple[j,r,w[z],typ(x,z),typ(y,z)].add(tuple(sorted(c for i,c in enumerate(w)if i not in (x,y,z))))
    return pair,triple
def fall(a,h):return prod(range(a-h+1,a+1))
def weights(bag,j,x,y):
    f=Counter(bag)
    a=Q(6,prod(fac(z)for z in f.values()))
    for c,h in ((0,x),(j,y)):
        t=[f[c,i] for i in range(3)]
        a*=Q(prod(fall(u,v)for u,v in zip(h,t)),fall(sum(h),sum(t)))
    return a
def check(mon,degree):
    # mon lists (rational coefficient, multiset of colors)
    S=sum(q for q,_ in mon)
    A=sum(abs(q)for q,_ in mon)
    G=[sum(q*w.count(j)for q,w in mon)for j in range(6)]
    norm2=(sum(x*x for x in G)-Q((S*degree)**2,6))/36**(degree-1)
    assert norm2>=0
    if degree==3:
        a=S/216-Q(1,21)
        assert a>=0 and Q(21,40)*A<=20
        assert norm2<=(Q(77,100)+40*a)**2
    else:
        a=Q(1,2)-S/36
        assert a>=0 and A<=18
        assert norm2<=(1+40*a)**2
def main():
    pair,triple=tables();N=T=0
    grid=[(a,b,8-a-b) for a in range(9)for b in range(9-a)]
    for j in range(1,6):
        outer=set(range(6))-{0,j}
        for r in range(3):
            if r==arc(0,j):continue
            good=[(Q(6),w) for w in combinations(outer,3)]
            for x,y in product(grid,repeat=2):
                bad=[(-weights(b,j,x,y),tuple(i for i,s in b)) for b in pair[j,r]]
                check(good+bad,3);N+=1
            for h,a,b in product(range(6),range(3),range(3)):
                if (h==0 or arc(0,h)==a) and (h==j or arc(j,h)==b):continue
                good=[(Q(2),w)for w in combinations(outer-{h},2)] if h in outer else []
                wrong=[(Q(1+int(w[0]!=w[1])),w) for w in triple[j,r,h,a,b]]
                check(good+wrong,2);T+=1
    print('ordered pair indices',N,'triple cases',T,'PASS')
if __name__=='__main__':main()
