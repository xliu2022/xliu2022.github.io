"""Check the hereditary rigidity theorem independently, from explicit edge lists.
No graph library, canonical catalog or old numerical flag data is needed here."""
from collections import Counter
from itertools import permutations,combinations
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
PAIR=[[(i,i+1) for i in range(5)],[(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(3,5)]]
S=(3,7,8,10,12,13,14,15,16,18,21,22,23,25,26)
R=(1,9,19,0,6,2)
def pair(i,j):
    lo,hi=sorted((i,j))
    return hi*(hi-1)//2+lo
def template():
    labels=[('a',i) for i in range(6)]+[('b',i) for i in range(6)]+[('c',i,j) for i,j in combinations(range(6),2)]
    def linked(x,y):
        if x==y:return False
        if x[0]>y[0]:x,y=y,x
        if x[0]==y[0]:return x[0]=='c' and set(x[1:]).isdisjoint(y[1:])
        if y[0]=='c':return x[1] in y[1:]
        return x[1]!=y[1]
    return [[int(linked(x,y)) for y in labels] for x in labels]
def prime(n,edges):
    es={frozenset(x) for x in edges}
    return not any(all(len({frozenset((x,y)) in es for y in part})==1 for x in set(range(n))-set(part))
                   for k in range(2,n) for part in combinations(range(n),k))
def verify():
    B=template();N=27
    edge_tables=[]
    for es in PAIR:
        assert prime(6,es)
        edge_tables.append({sum(1<<pair(p[u],p[v]) for u,v in es) for p in permutations(range(6))})
    assert edge_tables[0].isdisjoint(edge_tables[1]);bad=set.union(*edge_tables)
    def code(s):return sum(B[s[i]][s[j]]<<pair(i,j) for j in range(len(s)) for i in range(j))
    assert all(code(t) not in bad for t in combinations(range(27),6))
    pairs=[(i,j) for i,j in combinations(range(N),2) if all(b in (i,j) or B[i][b]==B[j][b] for b in R)]
    singles=sorted(set(range(N))-{x for p in pairs for x in p})
    assert tuple(singles)==S and len(pairs)==6;groups=[(v,) for v in S]+pairs
    w8_edges=[(j,(j+1)%8) for j in range(8)]+[(j,j+4) for j in range(4)]
    w8={sum(1<<pair(v[i],v[j]) for i,j in w8_edges) for v in permutations(range(8))}
    wsets=[sub for sub in combinations(S,8) if code(sub) in w8];assert len(wsets)==5
    def attachment(i):
        return {sum(B[i][v]<<k for k,v in enumerate(S))|(sum(1<<k for k,v in enumerate(S) if v==i) if t else 0) for t in [0,1]}
    colors=[attachment(i) for i in range(N)];external={0,2**len(S)-1}
    canonical=set.union(*colors,external);assert len(canonical)==44
    # DFS assignment in landmark order; the latest bit and four earlier bits
    # cover every five-element restriction exactly when it becomes available.
    prefixes={0};rows=[]
    for k in range(len(S)):
        tests=[]
        for a in combinations(range(k),4):
            idx=(*a,k);g=code([S[i] for i in idx])
            reject={word for word in range(32) if g|(word<<10) in bad}
            if reject:tests.append((idx,reject))
        extended={v|(bit<<k) for v in prefixes for bit in [0,1]}
        prefixes={v for v in extended if all(sum(((v>>i)&1)<<j for j,i in enumerate(idx)) not in reject for idx,reject in tests)}
        rows.append(len(prefixes))
    assert prefixes==canonical
    # Use ordered endpoints; count witnesses directly against concrete edge lists.
    witnesses={};four={s:code(s) for s in combinations(S,4)}
    def link(v,k):return B[v][k] if v<27 else v-27
    for i in range(27):
        for j in range(i+1,29):
            counts=[0,0]
            for ss,low in four.items():
                if i in ss or j in ss:continue
                a=sum(link(i,u)<<k for k,u in enumerate(ss));b=sum(link(j,u)<<k for k,u in enumerate(ss))
                expectation=link(j,i);g=low|(a<<6)|(b<<10)|((1-expectation)<<14)
                for h,tab in enumerate(edge_tables):counts[h]+=int(g in tab)
            assert sum(counts)>0;witnesses[i,j]=counts
    assert len(witnesses)==405
    def mismatch(g,v):
        return sum(j not in g and len({B[i][j] for i in g})==1 and ((v>>k)&1)!=B[g[0]][j] for k,j in enumerate(S))
    # Among raw rows satisfying all fixed coarse entries of a mixed cell,
    # count every forbidden five-landmark witness, even when some intersect.
    five=[(tuple(S.index(j) for j in t),{w for w in range(32) if (code(t)|(w<<10)) in bad}) for t in combinations(S,5)]
    min_clean=10**9;total_clean=0
    for group in pairs:
        star=[j for j,v in enumerate(S) if len({B[i][v] for i in group})>1]
        fixed=sum(B[group[0]][v]<<j for j,v in enumerate(S) if j not in star)
        for pattern in range(1<<len(star)):
            c=fixed|sum(((pattern>>a)&1)<<j for a,j in enumerate(star))
            if c in canonical:continue
            ct=sum(sum(((c>>j)&1)<<a for a,j in enumerate(ix)) in forbidden for ix,forbidden in five)
            min_clean=min(min_clean,ct);total_clean+=1
    assert min_clean>0
    assert all(set(u for u,g in enumerate(groups) if any(mismatch(g,v)==0 for v in colors[i]))=={next(u for u,g in enumerate(groups) if i in g)} for i in range(27))
    ext_min=[min(mismatch(g,v) for g in groups) for v in sorted(external)]
    assert min(ext_min)>=1
    xi=F(7,50000);lower=F(1,40);upper=F(87,1000)
    assert (F(1,27)-lower)**2>xi and (upper-F(2,27))**2>xi
    P=1-xi/lower**2;C=(2*xi/lower)/P
    L=F(345600,7174453);assert C<F(3,200) and upper+C<F(11,100)
    assert (6+C)*C**4<L and L>F(48,1000)
    return dict(anchors=S,ambiguous_pairs=pairs,wagner_landmark_subsets=wsets,prefix_counts=rows,one_vertex_signatures=len(canonical),noncanonical=(1<<15)-len(canonical),
                pair_rules=len(witnesses),min_four_vertex_witnesses=min(map(sum,witnesses.values())),max_four_vertex_witnesses=max(map(sum,witnesses.values())),
                uniform_code_min_mismatches=ext_min,zero_mismatch_coarse_classes_per_color=1,clean_mixed_invalid_codes=total_clean,min_clean_mixed_five_witnesses=min_clean,
                coarse_cost_upper=str(xi),min_single_mass=str(lower),max_coarse_mass=str(upper),seed_probability_lower=str(P),
                incidence_error_upper=str(C),external_mass_upper=str(C),mass_of_each_canonical_cell_upper=str(upper+C),
                candidate_inducibility=str(L))
if __name__=='__main__':print(json.dumps(verify(),indent=2))
