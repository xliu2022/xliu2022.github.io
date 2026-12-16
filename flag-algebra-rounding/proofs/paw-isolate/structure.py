"""Exact support, template density and one-vertex extension checks."""
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction
from collections import Counter
from pathlib import Path
from hashlib import sha256
import gzip,json
if not __debug__:raise RuntimeError("Enable assertions")
ROOT=Path(__file__).resolve().parent
def edge(i,j):return int(i==j or i//4==j//4 and i//2!=j//2)
def encoded(n,adj):
    return tuple(sum(1<<j for j in range(n) if i==j or adj(i,j)) for i in range(n))
def representable(rows):
    reps=list(dict.fromkeys(rows))
    reps=[rows.index(x) for x in reps]
    picked=[]
    def search(k):
        if k==len(reps):return True
        for i in range(8 if k else 1):
            if i in picked:continue
            if any(edge(i,t)!=((rows[reps[k]]>>reps[j])&1) for j,t in enumerate(picked)):continue
            picked.append(i)
            if search(k+1):return True
            picked.pop()
        return False
    return search(0)
def extensions():
    legal={sum(edge(i,j)<<j for j in range(8)) for i in range(8)}
    assert len(legal)==8 and min((i^j).bit_count() for i,j in combinations(legal,2))==2
    hist=Counter()
    for m in range(256):
        def supported(v):
            def adj(i,j):
                if not i or not j:return (m>>v[i+j-1])&1
                return edge(v[i-1],v[j-1])
            return representable(encoded(len(v)+1,adj))
        bad=next((k for k in range(1,8) if any(not supported(v) for v in combinations(range(8),k))),0)
        assert bool(bad)==(m not in legal)
        hist[bad]+=1
    print("Legal patterns and distribution by shortest obstruction (0 = legal)",sorted(legal),sorted(hist.items()))
def lower():
    # phi(a+b sqrt(3)) is represented by the integer pair a,b.
    total=[0,0]
    for v in product(range(8),repeat=5):
        if sorted(sum(edge(i,j) for j in v)-1 for i in v)!=[0,1,2,2,3]:continue
        a,b=1,0
        for i in v:
            e=1 if i<4 else -1
            a,b=3*a+3*b*e,e*a+3*b
        total[0]+=a;total[1]+=b
    assert total[1]==0 and Fraction(total[0],24**5)==Fraction(5,32)
    print("All 32768 label samples, exact density 5/32")
def support():
    raw=gzip.decompress((ROOT/'slacks.txt.gz').read_bytes());info=json.loads((ROOT/'report.json').read_text())
    assert sha256(raw).hexdigest()==info['slacks_sha256']
    hosts=(ROOT/'hosts.g6').read_bytes().splitlines()
    assert len(hosts)==12346 and [s.split()[0] for s in raw.splitlines()]==hosts
    slack=[int(s.split()[1]) for s in raw.splitlines()]
    assert min(slack)==0 and slack.count(0)==99
    m=min(x for x in slack if x>0)
    assert m==int(info['minimum_positive_numerator']) and m*110000>int(info['denominator'])
    for h,t in zip(hosts,slack):
        def adj(i,j):
            if i>j:i,j=j,i
            p=j*(j-1)//2+i
            return (h[1+p//6]-63)&(32>>(p%6))
        assert representable(encoded(8,adj))==(t==0)
    print("All 12346 equality tests passed, positive slacks exceed 1/110000")
if __name__=='__main__':
    lower();extensions();support()
