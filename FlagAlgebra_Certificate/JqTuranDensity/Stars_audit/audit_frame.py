"""Independent recomputation for Stars §4, local/inner/frame. Python 3.11+.
Run python -I Stars_audit/audit_frame.py. No script from the original package is used.
"""
import json
import runpy
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations,permutations,product
from math import comb, floor
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required")
audit = runpy.run_path(str(Path(__file__).with_name('audit_marked.py')))
BASE = audit['BASE']/'q3'
subsets,decode,move,completions,matrix,flag_index = [
    audit[name] for name in ('subsets','decode','move','completions','matrix','flag_index')]
P = F(9,14)
U = F(642858,10**6)
L = F(12419,20000)
LPRIME = P - F(27,1220) + F(1,10**6)
GOAL = F(52,10**6)


def frame_values(scale):
    # Affine F_3^2 with one point at infinity for each slope and the verticals.
    pts = range(13)
    lines = [frozenset({9,10,11,12})]
    for b in range(3):
        lines.append(frozenset({12}|{3*b+y for y in range(3)}))
        for m in range(3):
            lines.append(frozenset({9+m}|{3*x+(m*x+b)%3 for x in range(3)}))
    assert len(set(lines))==13 and all(len(t)==4 for t in lines)
    assert all(sum(set(pair)<=line for line in lines)==1 for pair in combinations(pts,2))

    triples = {frozenset(t) for t in combinations(pts,3)
               if not any(set(t)<=line for line in lines)}
    frames = [t for t in combinations(pts,4)
              if all(frozenset(e) in triples for e in combinations(t,3))]
    all_frames = set(map(frozenset,frames))
    assert len(frames)==len(triples)==234

    def code(A,x):
        return sum(1<<h for h,(i,j) in enumerate(subsets(4,2))
                   if frozenset((A[i],A[j],x)) in triples)

    @cache
    def slots(A,x):
        return tuple(i for i in range(4) if (set(A)-{A[i]})|{x} in all_frames)

    seen = set()
    for A in frames:
        assert len({code(A,x) for x in pts})==13
        diag = frozenset(x for x in pts if len(slots(A,x))==0)
        assert diag in triples and diag not in seen
        seen.add(diag)
        assert all({1:3,2:5,0:4}[len(slots(A,x))]==code(A,x).bit_count() for x in pts)
    print('Frames and diagonal triples',len(frames),len(seen),flush=True)
    A = frames[0]
    color = {code(A,x):x for x in pts}

    @cache
    def reverse(x,y,j):
        candidates = []
        for t in pts:
            if j in slots(A,t):
                B = A[:j]+(t,)+A[j+1:]
                candidates.append(F(1,sum(len(slots(B,z)) for z in (x,y,A[j]))))
        return sum(candidates),max(candidates)

    @cache
    def comparison_cost(x,y,errors):
        if not errors:
            return F(0)
        # Each possible third color and each replacement of either endpoint.
        U0 = F(0)
        for z in pts:
            if frozenset((x,y,z)) not in triples:
                continue
            count = sum(len(slots(A,i)) for i in (x,y,z))
            if count:
                for i in (x,y):
                    for j in slots(A,i):
                        if errors-{j}:
                            U0 += F(3,count)
        V1,V2 = F(0),F(0)
        for j in errors:
            if frozenset((A[j],x,y)) in triples:
                total,peak = reverse(x,y,j)
                V1 += 3*total
                V2 += 3*peak
        L0 = {len(slots(A,i)) for i in (x,y)}=={0,2}
        return (F('0.35')+F('0.0947')*U0+F('0.080')*V1+F('0.235')*V2+
                6*F('0.080')**2/F('0.425')*L0)

    scores = {}
    for u,v in product(range(64),repeat=2):
        x,y = color.get(u),color.get(v)
        if x is None or y is None:
            cost = F('0.0001')*(x is None) + F('0.025')*(x is None and y is not None)
            scores[u,v] = [floor(scale*(GOAL-cost))]*16
            continue
        var = (x==y)-F(1,13)
        states = []
        for m in range(16):
            errors = frozenset(j for j,a in enumerate(A) if not a==x==y and
                bool(m&(1<<j)) != (frozenset((a,x,y)) in triples))
            estimate = GOAL-14*var-comparison_cost(x,y,errors)
            states.append(floor(scale*estimate))
        scores[u,v] = states
    assert sum(map(len,scores.values()))==65536
    return scores


# For a graph of missing pairs, precompute the orbit on all n vertices,
# including isolated ones. When extra universal vertices are added to the
# actual link only the location count of the nonisolated support changes.
names = {}
def link_type(n,edges,r=0):
    if (n,edges) not in names:
        orbit = set(move(edges,p) for p in permutations(range(n)))
        core_size = len(set(i for e in edges for i in e))
        mob = len(orbit)//comb(n,core_size)
        assert mob*comb(n,core_size)==len(orbit)
        biggest = max(k for k in range(n+1) if any(
            not any(e in edges for e in combinations(t,2)) for t in combinations(range(n),k)))
        canonical = min(orbit)
        # The lexicographically least sorted edge list uses the lowest labels.
        assert set(i for e in canonical for i in e)==set(range(core_size))
        for rep in orbit:
            names[n,frozenset(rep)] = (biggest,core_size,mob,canonical)
    lim,size,mob,canon = names[n,edges]
    return lim+r,(n+r,canon,mob*comb(n+r,size))


def fixed(n,m):
    return {e:e in decode(n,2,m) for e in subsets(n,2)}


def links(d,name,p):
    residual = defaultdict(int)
    def put(n,x,bits=None,r=0):
        for edges in completions(subsets(n,2),bits or {}):
            limit,key = link_type(n,edges,r)
            if limit<=4:
                residual[key] += x
    def mean(x):
        put(0,x)
        put(2,-x,{(0,1):True})
    def centered(x):
        put(0,p*x)
        mean(-x)

    s = d['scale']
    assert s>0
    if name=='frame':
        centered(d['objective'])
    else:
        assert not d['reg'] and not d['link_reg']
        assert d['density']>=0 and d['objective']==s
        put(0,s*(L if name=='local' else LPRIME))
        mean(-s)
        put(3,F(s,20),{(0,1):False,(0,2):False})
        centered(-d['density'])
        if name=='inner':
            u = d['variance']
            assert u>=0
            centered(-u)
            factor = F(5,8)*u
            put(4,factor,{(0,1):False,(2,3):False})
            mean(-factor*2*p)
            put(0,factor*p*p)

    for r,a,g,op,flags,packed in d['link']:
        assert op in ('mass','no') and 0<=r<=4
        A = matrix(packed)
        assert len(A)==len(flags)
        for i in range(len(flags)):
            for j in range(i+1):
                if not A[i][j]:
                    continue
                graph = fixed(a,g)
                n = a
                for idx in (i,j):
                    k,mask = flags[idx]
                    vertices = list(range(a))+list(range(n,n+k))
                    fresh = [e for e in subsets(a+k,2) if max(e)>=a]
                    assert 0<=mask<2**len(fresh)
                    for h,(x,y) in enumerate(fresh):
                        graph[vertices[x],vertices[y]] = bool(mask&(1<<h))
                    n += k
                val = -A[i][j]*(1 if i==j else 2)
                put(n,val,graph,r)
                if op=='mass':
                    put(n+1,-val,graph,r)
    for n,m,x in d['link_extend']:
        put(n,x,fixed(n,m))
        put(n+1,-x,fixed(n,m))
    for n,m,x in d['link_reg']:
        bits = fixed(n,m)
        put(n,x*p,bits)
        bits[n,n+1] = False
        put(n+2,-x,bits)
    bridge = defaultdict(int)
    for m,x in d['link_to_six']:
        bridge[link_type(5,decode(5,2,m))[1]] += x
    table = []
    for present in range(1024):
        m = 1023-present
        key = link_type(5,decode(5,2,m))[1]
        put(5,-bridge[key],fixed(5,m))
        table.append(bridge[key])
    lower = defaultdict(int)
    for (k,canon,card),val in residual.items():
        if k:
            lower[k] = min(lower[k],F(val,card))
        else:
            lower[k] = val
    assert len(residual)==361
    return sum(lower.values())/s,table


def scaled(v):
    assert v.denominator==1
    return v.numerator


def six(d,name,p,orbit,bridge):
    s = d['scale']
    scores = frame_values(s) if name=='frame' else None
    unit,cuts = audit['cut_data'](3,d)
    A = {tuple(key):matrix(data) for key,data in d['H']}
    indices = {r:flag_index(r) for r in (0,1,3,7,15)}
    full = defaultdict(list)
    for n,packed in d['full']:
        assert 0<=n<=4
        block = matrix(packed)
        assert len(block)==64
        full[2**n-1].append(block)
    reg = Counter()
    for r,x in d['reg']:
        assert r in range(16)
        reg[r] += x
    assert len(A)==len(d['H'])==8
    assert sum(len(d[k]) for k in ('H','full','link'))==90
    assert len(d['cuts'])==(379 if name=='frame' else 249)
    ball,pivot,star = [d[k] for k in ('ball','pivot','star')]
    assert min(ball,pivot,star)>=0
    if name=='local':
        assert ball==pivot==star==0 and U>P
    threshold = LPRIME if name=='frame' else L
    ball_p,pivot_p,star_bound = (scaled(v) for v in (ball*p,pivot*p,star*threshold))
    penalty = scaled(F(star,20))
    reg_exp = [scaled(p*reg[r]) for r in range(16)]

    # Index every event by the actual positions of its trials.
    triples = {e:1<<k for k,e in enumerate(subsets(6,3))}
    def masks(sets):
        return [triples[tuple(sorted(t))] for t in sets]
    def code(m,bits):
        return sum(1<<h for h,b in enumerate(bits) if m&b)
    def pair(i,j):
        return masks([(0,1,i),(0,1,j),(0,i,j),(1,i,j)])
    def state(m,bits):
        return sum(w for w,b in zip((1,1,3,6),bits) if m&b)
    left,right = [masks([(i,j,k) for i,j in subsets(3,2)]) for k in (3,4)]
    first,second = pair(2,3),pair(4,5)
    link = masks([(0,i+1,j+1) for i,j in subsets(5,2)])
    def selected(m,i):
        return bool(m&triples[0,1,i]) and not m&(triples[0,2,i]|triples[1,2,i])
    def R(m,i,j):
        return not m&(triples[0,i,j]|triples[1,i,j])
    residual = [0]*2136
    for r,u,v in product(range(16),range(64),range(64)):
        lo = r + 16*u + 1024*v
        base = reg_exp[r] - A['e',int(bool(lo&triples[0,1,2]))][code(lo,left)][code(lo,right)]
        if r in indices:
            labels = indices[r]
            base -= A['4',r.bit_count()][labels[u]][labels[v]]
            base -= sum(block[u][v] for block in full[r])
        # Pivot uses 2,3,4 in N(01). The relation here is reflexive on
        # repeated labels, but in these six-position scores labels are distinct.
        if all(lo&triples[0,1,i] for i in (2,3,4)) and R(lo,2,3) and R(lo,2,4):
            base -= (pivot_p - pivot*bool(lo&triples[2,3,4])) if R(lo,3,4) else 3*pivot
        extra = 0
        if lo&triples[0,1,2] and all(selected(lo,i) for i in (3,4,5)):
            base -= ball_p+star_bound+3*penalty*(not R(lo,3,4))
            extra = ball+star-penalty*bool(lo&triples[2,3,5])
        row = A['pair',][state(lo,first)]
        for suffix in range(4):
            m = lo + 65536*suffix
            common = base - reg[r]*bool(m&triples[0,4,5]) + bridge[code(m,link)] - row[state(m,second)]
            for last in range(suffix,16,4):
                word = lo + 65536*last
                val = common + extra*bool(word&triples[3,4,5])
                if scores is not None and r==15:
                    val += scores[u,v][last]
                residual[orbit[word]] += unit*val + cuts[last][lo]
    counts = Counter(orbit)
    assert len(counts)==len(residual)==2136
    return min(F(value,unit*s*counts[k]) for k,value in enumerate(residual))


EXPECTED = {
    'local':(F(2633748838388511068197,312500000000000000000000000),
             F(-1236398028572413,5000000000000000000000),
             F(2556473961602735255697,312500000000000000000000000)),
    'inner':(F(243479480559129245715467,747250000000000000000000000000),
             F(-12948096479497618697,100000000000000000000000000),
             F(293449659232166580004269,1494500000000000000000000000000)),
    'frame':(F(26133098268974376830607,31850000000000000000000000000),
             F(3215550191913838824151,16124062500000000000000000000000000),
             F(1889983459174067169190516843,2303437500000000000000000000000000))
}


if __name__=='__main__':
    orbit = audit['orbits']()
    for name in ('local','inner','frame'):
        d = json.loads((BASE/f'{name}.json').read_text(encoding='utf-8'))
        p = F(*d['p'])
        assert p==(U if name=='local' else P)
        print(name,p,flush=True)
        link_min,bridge = links(d,name,p)
        print('Link contribution',link_min,flush=True)
        six_min = six(d,name,p,orbit,bridge)
        print('Six-position contribution',six_min,flush=True)
        gap = link_min + six_min
        print('Certified residual lower bound',gap,flush=True)
        assert gap>0 and (link_min,six_min,gap)==EXPECTED[name]
