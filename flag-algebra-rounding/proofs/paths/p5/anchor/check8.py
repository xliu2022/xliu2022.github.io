"""Check order-eight flag inequalities with Python integers (Python 3.10+).
The proof and the encoding are described in README.md. NumPy is used for indexing and small-integer dot products.
"""
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
import json
import numpy as np
from eight import graphs8

V = tuple(range(8))
UNIT = factorial(8)
SCALE = 10**12

def edge(i,j):
    if i>j:
        i,j = j,i
    return 1 << (j*(j-1)//2+i)

def pairs(p):
    return [edge(p[i],p[j]) for j in range(len(p)) for i in range(j)]

def encode(g, masks):
    a = 0
    for b in reversed(masks):
        a = 2*a + bool(g & b)
    return a

def pathcodes(k):
    return {sum(edge(i,j) for i,j in zip(p,p[1:])) for p in permutations(range(k))}

def setup(t, selected):
    """Tables of all flags and root orderings. Unlisted types have vector 0."""
    roots = tuple(range(t))
    m = (8-t)//2
    extras = tuple(range(t,t+m))
    b = comb(t,2)
    raw = range(1 << (m*t + comb(m,2)))
    # A flag labels only its roots. Minimise over permutations of the extras.
    mask_sets = [pairs(roots+p)[b:] for p in permutations(extras)]
    canon = [min(encode(i<<b, s) for s in mask_sets) for i in raw]
    codes = sorted(set(canon))
    rank = {x:i for i,x in enumerate(codes)}
    actions = {}
    # For each root permutation, act on the entire extension and rerank.
    for p in permutations(roots):
        masks = pairs(p+extras)[b:]
        actions[p] = [rank[canon[encode(x<<b,masks)]] for x in raw]
    info = {}
    for c in selected:
        for p in permutations(roots):
            # If the observed root graph has code g, the new order q gives c.
            g = encode(c,pairs(p))
            assert g>=c
            q = tuple(p.index(i) for i in roots)
            assert encode(g,pairs(q)) == c
            if g in info:
                assert info[g][0] == c
            else:
                info[g] = (c,actions[q])
    sym = {}
    for c in selected:
        sym[c] = [[actions[p][x] for x in codes] for p in permutations(roots)
                  if encode(c,pairs(p)) == c]
    return len(codes),info,sym

def averages(vectors, w, actions, count):
    """Gram matrix averaged over root symmetries, times UNIT/count."""
    assert len(vectors) == w
    assert all(len(row)==len(vectors[0]) for row in vectors)
    assert all(type(x) is int for row in vectors for x in row)
    # Each part has absolute value below 2^23. Products below 2^46
    # summed at most 1024 times fit in signed 64-bit arithmetic.
    # Cast to Python integers before reassembling the limbs.
    assert 0<len(vectors[0])<=1024
    assert all(abs(x)<2**62 for row in vectors for x in row)
    V=np.asarray(vectors,dtype=np.int64)
    sign=np.sign(V)
    parts=[sign*((np.abs(V)>>i)&((1<<23)-1)) for i in (0,23,46)]
    gram=np.zeros((w,w),dtype=object)
    for i,X in enumerate(parts):
        for j,Y in enumerate(parts):
            gram+=(X@Y.T).astype(object)*(1<<(23*(i+j)))
    assert UNIT % (count*len(actions)) == 0
    factor = UNIT//(count*len(actions))
    M=np.zeros((w,w),dtype=object)
    for p in actions:
        M+=gram[np.ix_(p,p)]
    return M*factor

def extract(graphs,masks):
    result=np.zeros(len(graphs),dtype=np.int32)
    for b in reversed(masks):
        result=2*result+((graphs & b)!=0)
    return result

def partitions(t):
    for roots in combinations(V,t):
        rest = tuple(v for v in V if v not in roots)
        splits = []
        for half in combinations(rest[1:],len(rest)//2-1):
            a = (rest[0],)+half
            b = tuple(v for v in rest if v not in a)
            splits.append((pairs(roots+a)[comb(t,2):],pairs(roots+b)[comb(t,2):]))
        yield pairs(roots),splits

def all_types():
    # The first vertex is the distinguished one.
    tab=[min(encode(g,pairs((0,)+p)) for p in permutations((1,2,3))) for g in range(64)]
    types=sorted(set(tab))
    assert len(types)==20
    print('stationarity types',types)
    rank=[types.index(c) for c in tab]
    terms=[]
    for r in combinations(V,3):
        p=tuple(x for x in V if x not in r)
        terms.append((pairs(p),[pairs((i,)+r) for i in p]))
    return terms,rank

def stationarity(g,weights,paths,D,terms,rank):
    num = den = 0
    for five,extensions in terms:
        w=sum(weights[rank[encode(g,h)]] for h in extensions)
        den+=w
        if encode(g,five) in paths:num+=w
    assert D%(280*SCALE)==0
    factor=D//(280*SCALE)
    return factor*num,D+factor*den

def check():
    data = json.loads(Path(__file__).with_name("bounds8.json").read_text())
    ks = sorted(map(int,data['certificates']))
    graphs = graphs8()
    print(len(graphs),'graphs',flush=True)
    D = UNIT*SCALE**2
    scores = {}
    for k in ks:
        paths = pathcodes(k)
        subsets = [pairs(p) for p in combinations(V,k)]
        assert D % len(subsets) == 0
        scores[k] = [sum(encode(g,s) in paths for s in subsets)*(D//len(subsets))
                     for g in graphs]
    for t in (0,2,4,6):
        rows = {k:{c:v for a,c,v in data['certificates'][str(k)] if a==t} for k in ks}
        selected = sorted(set(c for k in ks for c in rows[k]))
        w,info,sym = setup(t,selected)
        choices = list(partitions(t))
        count = sum(len(splits) for _,splits in choices)
        print('roots',t,'partitions',count,'flag counts per type',w,flush=True)
        assert ks==[5]
        G=np.array(graphs,dtype=np.int64)
        assert set(info)==set(range(1<<comb(t,2)))
        code=np.array([selected.index(info[q][0]) for q in range(len(info))])
        actions=np.array([info[q][1] for q in range(len(info))])
        lookup=np.array([averages(rows[5][c],w,sym[c],count) for c in selected],dtype=object)
        values=np.asarray(scores[5],dtype=object)
        for masks,splits in choices:
            root=extract(G,masks)
            for left,right in splits:
                i=actions[root,extract(G,left)]
                j=actions[root,extract(G,right)]
                values+=lookup[code[root],i,j]
        scores[5]=values.tolist()
        assert all(type(x) is int for x in scores[5])
    for k in ks:
        assert k==5
        weights = data['root_coefficients']
        assert len(weights)==20 and all(type(w) is int for w in weights)
        assert max(map(abs,weights))<=2*SCALE
        terms,rank=all_types()
        values=[]
        for g,s in zip(graphs,scores[k]):
            extra,denominator=stationarity(g,weights,paths,D,terms,rank)
            assert 25*denominator>6*D
            values.append((s+extra,denominator))
        print('minimum multiplier',Fraction(min(v for u,v in values),D))
        return graphs,values,Fraction(data['limits'][str(k)])
