"""All conditional single-pair gains. Bounds via integer isolating intervals."""
from itertools import combinations_with_replacement as multisets
from collections import Counter
from math import factorial,prod
if not __debug__:raise RuntimeError("Enable assertions")
R=10**16
def small_root(poly):
    lo,hi=0,R//4
    assert poly(lo)>0>poly(hi)
    while hi-lo>1:
        i=(lo+hi)//2
        if poly(i)>0:lo=i
        else:hi=i
    assert poly(lo)>0>poly(hi)
    return [(lo,hi),(R-hi,R-lo)]
s=small_root(lambda x:R*R-6*x*(R-x))
def edge(i,j):return int(i==j or (i//4==j//4 and i//2!=j//2))
def audit(k=5):
    weights=[p for p in s[::-1] for _ in range(4)]
    labels=range(len(weights));den=4*R;target=[0,1,2,2,3]
    tail=[]
    for v in multisets(labels,k-2):
        c=factorial(k-2)//prod(factorial(j) for j in Counter(v).values())
        low,high=[c*prod(weights[i][b] for i in v) for b in (0,1)]
        deg=[sum(edge(i,j) for j in v)-1 for i in v]
        tail.append((v,deg,low,high))
    lower=den**(k-2);minpair=None
    classes=[(i,i+d) for i in [0,4] for d in range(3)]+[(0,4)]
    for a,b in classes:
        u=edge(a,b);lo=hi=0
        for v,d,x,y in tail:
            l=[edge(a,i) for i in v];r=[edge(b,i) for i in v]
            z=[i+j+w for i,j,w in zip(l,r,d)]
            def hit(t):return sorted([sum(l)+t,sum(r)+t]+z)==target
            h=hit(u)-hit(1-u)
            if h>0:lo+=x;hi+=y
            if h<0:lo-=y;hi-=x
        assert 1000*lo>13*den**3
        if lo<lower:lower=lo;minpair=(a,b)
        bot=lo*10**9//den**(k-2);top=-((-hi*10**9)//den**(k-2))
        print(k,a,b,bot,top)
    print('k =',k,'minimum lower endpoint at',minpair,'greater than',lower*10**9//den**(k-2),'units of 1e-9')
if __name__=='__main__':
    audit()
