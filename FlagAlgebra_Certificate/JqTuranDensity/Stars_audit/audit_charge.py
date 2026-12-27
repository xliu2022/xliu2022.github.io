"""Independent audit of (4.10)–(4.13) in Section 4.

Only charge.json, orbits.json, low.json are read from the submission.
Needs Python 3.10+ and NumPy 2.0+ for bitwise_count. Use ordinary Python,
with assertions enabled. All scores are integers in millionths.
"""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb
import json
from pathlib import Path
import numpy as np

if not __debug__:
    raise ValueError('Run without -O')

ROOT=Path(__file__).resolve().parents[1]/'Stars/Flag/q3'
def data(name):
    return json.loads((ROOT/(name+'.json')).read_text(encoding='utf-8'))

V=range(13)
ALL=frozenset(V)
RATES=data('charge')
SLOPE=(1_578_000,1_910_000)
LOSS=(785_000,2_270_000)

# Independent generation by incidence-preserving elementary shears.
P=[(1,i//3,i%3) for i in range(9)]+[(0,1,i) for i in range(3)]+[(0,0,1)]
LINES=[frozenset(i for i,(x,y,z) in enumerate(P) if (a*x+b*y+c*z)%3==0)
       for a,b,c in P]
AT=[[L for L in LINES if i in L] for i in V]
assert {len(s) for s in LINES}=={4} and all(len(T)==4 for T in AT)
assert all(len(a&b)==1 for a,b in combinations(LINES,2))

def group():
    lookup={tuple(k*x%3 for x in v):i for i,v in enumerate(P) for k in (1,2)}
    generators=[]
    for a,b in ((0,1),(1,2),(2,0)):
        image=[]
        for v in P:
            w=list(v)
            w[a]=(v[a]+v[b])%3
            image.append(lookup[tuple(w)])
        assert set(image)==ALL
        assert all(frozenset(image[i] for i in L) in LINES for L in LINES)
        generators.append(image)
    elements=[tuple(V)]
    seen=set(elements)
    for p in elements:
        for g in generators:
            z=tuple(g[x] for x in p)
            if z not in seen:
                elements.append(z)
                seen.add(z)
    assert len(elements)==5616
    image=np.zeros((13,4,len(elements)),dtype=np.int32)
    for j,p in enumerate(elements):
        moved={L:frozenset(p[i] for i in L) for L in LINES}
        for i in V:
            for d,L in enumerate(AT[i]):
                image[i,d,j]=AT[p[i]].index(moved[L])*4**p[i]
    assert {int(image[0,0,j]) for j,p in enumerate(elements) if p[0]==0}==set(range(4))
    return image

def classify():
    image=group()
    # Store C at each *actual* normalized code. Test each against a separate DFS.
    marked=np.zeros(4**12,dtype=np.uint8)
    representatives=[]
    for code in data('orbits')+data('low'):
        assert type(code) is int and 0<=code<4**13 and code%4==0
        digits=[code//4**i%4 for i in V]
        A=[AT[i][d] for i,d in enumerate(digits)]
        c=sum(comb(k,2) for k in Counter(A).values())
        assert 7<=c<=15 and c!=14
        values=image[V,digits,:].sum(axis=0)
        ids=np.unique(values[values%4==0]//4)
        assert code//4 in ids and not marked[ids].any()
        marked[ids]=c
        representatives.append((c,A))
    counts=Counter(c for c,A in representatives)
    ref=memoryview(marked)
    lines=[[LINES.index(x) for x in row] for row in AT]
    used=[0]*13
    used[lines[0][0]]=1
    hist=[0]*79
    def walk(i,c,index):
        if i==1:
            for j,l in enumerate(lines[i]):
                C=c+used[l]
                assert ref[index+j]==(C if C>=7 else 0)
                hist[C]+=1
            return
        for j,l in enumerate(lines[i]):
            used[l]+=1
            walk(i-1,c+used[l]-1,4*(index+j))
            used[l]-=1
    walk(12,0,0)
    assert sum(hist)==4**12 and sum(hist[7:])==2604550
    print('C, orbits, fixed-first assignments',[(c,counts[c],hist[c]) for c in range(7,16)],flush=True)
    return sorted(representatives,key=lambda t:-t[0])

def score(t,D,m,s,b):
    assert 0<=s<=min(m,D) and 0<=b<=3
    return RATES[t][min(9,D-s)][b][min(3,s)]+225000*int(m-s<=6)

def rates():
    million=10**6
    for t in (0,1):
        for j in range(10):
            for b in range(4):
                row=RATES[t][j][b]
                assert len(row)==4 and all(type(w) is int and w>=0 for w in row)
                assert row==sorted(row)
                for s in range(10):
                    x=row[min(3,s)]
                    if b:
                        assert x<=RATES[t][j][b-1][min(3,s)]
                    if s+j>=9:
                        assert x<=750010+140000*s
                    if 2*s>=b:
                        assert x>=750000
                    else:
                        y=row[b-s]
                        # Multiply the quadratic maximum by 48 * million**2.
                        assert 16*million*(2*million-3*y)+(2*million+3*(y-x))**2<=0
        # No asymptotic extrapolation needed. 0 <= D <= 54.
        for D in range(9,55):
            upper=13*750010+140000*(2*D)+225000*((9+2*D)//3)
            assert upper<=980000+SLOPE[t]*D-LOSS[t]

def geometry(A,c):
    E=[(i,j) for i,j in combinations(V,2) if i not in A[j] and j not in A[i]]
    assert len(E)==39+c
    incident=[sum(1<<e for e,edge in enumerate(E) if i in edge) for i in V]
    profiles=[]
    for i in V:
        W=[frozenset(j for j in V if i!=j and i not in A[j] and j not in line) for line in AT[i]]
        m=max(map(len,W))
        g=m-incident[i].bit_count()
        assert 0<=g<=3 and m<=9
        opts={}
        for U,T in combinations_with_replacement(W,2):
            penalty=2*m-len(U)-len(T)
            if penalty<3:
                opts[U&T]=min(opts.get(U&T,3),penalty)
        profiles.append((m,g,opts))
    assert sum(g for m,g,o in profiles)<=2*(15-c)
    if c==15:
        z,=ALL.intersection(*A)
        parts=[L-{z} for L in AT[z]]
        assert set(E)=={(i,j) for i,j in combinations(ALL-{z},2) if not any({i,j}<=T for T in parts)}
        assert profiles[z][:2]==(0,0)
        for i in ALL-{z}:
            m,g,opts=profiles[i]
            assert (m,g)==(9,0)
            for U,penalty in opts.items():
                assert penalty in (0,2)
                assert all(len(U&T)==(3 if penalty==0 else 2) for T in parts if i not in T)
    return E,incident,profiles

@cache
def families(n,H):
    """All H-subsets of n bits, as sorted uint64 masks, via Pascal recursion."""
    layers=[np.array([0],dtype=np.uint64)]+[np.array([],dtype=np.uint64) for _ in range(H)]
    for j in range(n):
        for h in range(min(H,j+1),0,-1):
            layers[h]=np.concatenate((layers[h],layers[h-1]+(1<<j)))
    assert all(len(r)==comb(n,h) for h,r in enumerate(layers))
    return layers

def minimal(sets):
    """Drop redundant supersets of already sufficient deletion masks."""
    if 0 in sets:
        return (0,)
    selected=set()
    for w in sorted(sets,key=int.bit_count):
        u=(w-1)&w
        while u and u not in selected:
            u=(u-1)&w
        if not u:
            selected.add(w)
    return tuple(selected)

def blockers(E,profiles,H):
    """Enumerate inclusion-minimal sufficient edge sets by branching on a
    surviving triangle. Each of its three vertices or three edges can cover it.
    Memoization is local to this graph. H is a cap on edge deletions.
    """
    ix={e:i for i,e in enumerate(E)}
    tv=[0]*13
    te=[0]*len(E)
    rows=[]
    for xyz in combinations(V,3):
        es=list(combinations(xyz,2))
        if not all(e in ix for e in es):
            continue
        idx=tuple(ix[e] for e in es)
        bit=1<<len(rows)
        rows.append((xyz,idx))
        for i in xyz:
            tv[i]|=bit
        for e in idx:
            te[e]|=bit

    @cache
    def hit(active,u,h):
        if not active:
            return (0,)
        if not (u or h):
            return ()
        vertices,edges=rows[active.bit_length()-1]
        options=set()
        if u:
            for j in vertices:
                options.update(hit(active&~tv[j],u-1,h))
                if 0 in options:
                    return (0,)
        if h:
            for e in edges:
                for w in hit(active&~te[e],u,h-1):
                    options.add(w|(1<<e))
        return minimal(options)

    @cache
    def initial(U):
        active=(1<<len(rows))-1
        for i in ALL-U:
            active &= ~tv[i]
        return active
    answers=[]
    for m,g,opts in profiles:
        costs=[]
        for k in range(3):
            possibilities=set()
            for U,base in opts.items():
                if base<=k:
                    possibilities.update(hit(initial(U),k-base,H))
                    if 0 in possibilities:
                        break
            costs.append(minimal(possibilities))
        answers.append(costs)
    initial.cache_clear()
    hit.cache_clear()
    return answers

def exact(E,profiles,incident,c,h,solutions,H,last=None):
    # E-subsets that contain a blocker are obtained by adjoining any disjoint
    # filler subset and locating the union in the sorted array of all h-sets.
    if last is None and h>=6:
        batches=[exact(E,profiles,incident,c,h,solutions,H,j) for j in range(h-1,len(E))]
        assert sum(comb(j,h-1) for j in range(h-1,len(E)))==comb(len(E),h)
        return tuple(max(row[t] for row in batches) for t in range(2))
    fixed=0 if last is None else 1<<last
    n=len(E) if last is None else last
    choose=h-(last is not None)
    layers=families(len(E),min(5,H))
    cuts=layers[choose][:comb(n,choose)]
    D=15-c+h
    totals=np.zeros((2,len(cuts)),dtype=np.int32)
    for i,(m,g,opts) in enumerate(profiles):
        b=np.full(len(cuts),3,dtype=np.uint8)
        for k in (2,1,0):
            for w in solutions[i][k]:
                if w>=2**n and (not fixed or w>=2*fixed):
                    continue
                w &= ~fixed
                r=choose-w.bit_count()
                if r<0:
                    continue
                if not w:
                    b[:]=k
                    break
                if r==choose-1:
                    b[(cuts&w)!=0]=k
                else:
                    extra=layers[r][:comb(n,r)]
                    filled=extra[(extra&w)==0]|w
                    b[np.searchsorted(cuts,filled)]=k
        a=np.bitwise_count(cuts&incident[i])+int(bool(fixed&incident[i]))
        for t in (0,1):
            table=np.array([[score(t,D,m,g+x,j) for j in range(4)]
                            for x in range(min(m-g,h)+1)],dtype=np.int32)
            totals[t]+=table[a,b]
    return tuple(int(x) for x in totals.max(axis=1))

def relaxed(profiles,c,h,solutions):
    D=15-c+h
    # A balanced split and recursive convolution, maximizing both tables.
    bounds=[]
    for (m,g,_),possible in zip(profiles,solutions):
        minima=[min((w.bit_count() for w in level),default=99) for level in possible]
        options=[]
        for a in range(min(h,m-g)+1):
            b=next((u for u,need in enumerate(minima) if need<=h-a),3)
            options.append(tuple(score(t,D,m,g+a,b) for t in range(2)))
        bounds.append(options)

    @cache
    def split(i,j,budget):
        if j==i+1:
            return bounds[i][budget] if budget<len(bounds[i]) else None
        middle=(i+j)//2
        best=None
        for k in range(budget+1):
            left=split(i,middle,k)
            right=split(middle,j,budget-k)
            if left is not None and right is not None:
                z=(left[0]+right[0],left[1]+right[1])
                best=z if best is None else (max(z[0],best[0]),max(z[1],best[1]))
        return best
    value=split(0,13,2*h)
    split.cache_clear()
    return value

def center(h):
    # Enumerate all 6 pair-of-parts deletion multiplicities. Within a part
    # use sorted integer triples to avoid repeated permutations.
    def part(t,d):
        b=3-(h-d)//3
        return max(sum(score(t,h,9,s,b) for s in q)
                   for q in combinations_with_replacement(range(d+1),3) if sum(q)==d)
    pairs=list(combinations(range(4),2))
    totals=set()
    for multiset in combinations_with_replacement(pairs,h):
        degrees=Counter(i for pair in multiset for i in pair)
        totals.add(tuple(sorted(degrees[i] for i in range(4))))
    results=[]
    for t in (0,1):
        parts=[part(t,d) for d in range(h+1)]
        results.append(score(t,h,0,0,0)+max(sum(parts[x] for x in deg) for deg in totals))
    return tuple(results)

def run():
    rates()
    hist=Counter()
    coverage=Counter()
    best={}
    exact_surplus={}
    last=None
    for c,A in classify():
        if c!=last:
            print('Examining C =',c,flush=True)
            last=c
        E,incident,profiles=geometry(A,c)
        H=min(c-7,5) if c==15 else c-7
        solutions=blockers(E,profiles,H)
        for h in range(c-6):
            if c==15 and (h==0 or h>=6):
                kind='center'
                costs=center(h)
            elif c in (9,10) or (11<=c<=13 and (h==0 or h>min(4,c-8))):
                kind='relaxed'
                costs=relaxed(profiles,c,h,solutions)
                direct=exact(E,profiles,incident,c,h,solutions,H)
                for t in (0,1):
                    assert direct[t]<=costs[t],(c,h,t,direct,costs)
                    w=980000+SLOPE[t]*(15-c+h)-LOSS[t]-direct[t]
                    key=(c,h,t)
                    exact_surplus[key]=min(w,exact_surplus.get(key,10**10))
            else:
                kind='exact'
                costs=exact(E,profiles,incident,c,h,solutions,H)
            hist[kind]+=1
            coverage[kind]+=comb(len(E),h)
            for t,value in enumerate(costs):
                slack=980000+SLOPE[t]*(15-c+h)-LOSS[t]*int(c!=15)-value
                assert slack>=0,(kind,c,h,t,slack,A)
                key=(c,h,t)
                best[key]=min(slack,best.get(key,10**10))
    print('Orbit/budget checks',dict(hist),'represented deletion sets',dict(coverage))
    for c in sorted({c for c,h,t in best}):
        print(c,[[best[c,h,t] for h in range(c-6)] for t in (0,1)])
    print('Minimum slack',min(best.values()),'at',[k for k,v in best.items() if v==min(best.values())])
    print('Compared margins',len(best),'relaxed and also direct',len(exact_surplus))
    print('Minima over relaxed cases',min(best[k] for k in exact_surplus),'and direct',min(exact_surplus.values()))
    print('Larger margins with direct enumeration',
          {k:v-best[k] for k,v in exact_surplus.items() if v!=best[k]})

if __name__=='__main__':
    run()
