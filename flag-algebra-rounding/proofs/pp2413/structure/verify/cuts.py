"""Finite verification of the support-swap identities and the one-cut accounting."""
from itertools import permutations,product,combinations
from collections import Counter
from functools import lru_cache
if not __debug__:raise RuntimeError('retain assertions')
@lru_cache(None)
def hit(w):return tuple(sorted(w).index(y)for y in w)==(1,3,0,2)
def swap():
    n=0
    for x in range(3):
        for a,b in combinations(range(4),2):
            for c,d in permutations(set(range(4))-{a,b}):
                parts=(c,d)
                change=hit(parts[:x]+(a,b)+parts[x:])-hit(parts[:x]+(b,a)+parts[x:])
                k=int((x==0 and c<a<d<b)or(x==2 and a<c<b<d))-int(x==1 and a<c<b and a<d<b)
                A=lambda z:int(x==0 and c<z<d)
                C=lambda z:int(x==1 and c>z and d>z)
                assert change==k+int(x==1 and a<d<c<b) and k>=A(a)-C(a)-A(b)
                n+=1
    print('PASS adjacent gain, signed comparison and one-root bound:',n)
def cuts():
    allgood=set();count=Counter()
    # x rank by band, y rank by band, ranks increasing inside ties, no monotonicity imposed
    for colors in product('LTRB',repeat=4):
        h=''.join(colors)
        X=[dict(L=0,T=1,B=1,R=2)[i]for i in colors]
        if X!=sorted(X):continue
        for p in permutations(range(4)):
            Y=[dict(L=1,T=2,B=0,R=1)[h[p.index(i)]]for i in range(4)]
            if Y!=sorted(Y):continue
            if hit(p):allgood.add(h)
            l=h.count('L')
            for threshold in range(5):
                w=tuple(sorted(p[:l],key=lambda k:k>=threshold))+p[l:]
                gain=hit(w)-hit(p)
                if gain:
                    count[h,gain]+=1
                    if gain<0:
                        assert h in ('LLLL','LLLR')
                        assert p[2]<threshold<=p[1] and p[2]<p[0]<p[3]<p[1]
                    if h=='LLBR':
                        assert p[1]<threshold<=p[0] and p[2]<p[1]<p[3]<p[0]
                if h=='LLBR' and p[1]<threshold<=p[0] and p[2]<p[1]<p[3]<p[0]:
                    assert gain==1
    assert allgood==set('LLLL LLLR LLRR LLBR LTRR LTBT LTBR LRRR TTTT TTBT RRRR BTBT BTBR BTBB BBBB'.split())
    print('PASS complete four-point case list:',len(allgood),sorted(allgood))
    print('PASS stable cut changes',dict(count))
def step():
    # Full interval between two same-side positions, an arbitrary interleaving by the opposite side.
    # Test the charge identity on all small L orders and all opposite-side binary words.
    trials=0
    for n in range(2,7):
        for p in permutations(range(n)):
            for bits in product((0,1),repeat=n-1):
                r=[i+.5 for i,v in enumerate(bits)if v]
                inv=[]
                for j,k in combinations(range(n),2):
                    c,d=p[j],p[k]
                    if c<=d:continue
                    u=sum(d<p[h]<c for h in range(j))
                    v=sum(d<p[h]<c for h in range(k+1,n))
                    m=sum(d<z<c for z in r)
                    inv.append((d,c,u,v,m))
                def val(q):
                    f=sum(hit(tuple(q[i]for i in s))for s in combinations(range(n),4))
                    f+=sum(hit(tuple(q[i]for i in s)+(z,))for s in combinations(range(n),3)for z in r)
                    f+=3*sum(hit((q[j],q[k],-1,z))for j,k in combinations(range(n),2)for z in r)
                    return f
                orig=val(p)
                for c0 in range(1,n):
                    q=sorted(p,key=lambda j:j>=c0)
                    assert val(q)-orig>=sum((3-u)*m-u*v for d,c,u,v,m in inv if d<c0<=c)
                    trials+=1
    print('PASS finite integral charge checks',trials)
swap();cuts();step()
