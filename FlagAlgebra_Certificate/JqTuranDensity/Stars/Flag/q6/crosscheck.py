"""Second exact check of the order-six certificate. Run python -I crosscheck.py.
This implementation uses a separate expansion and permutation generators.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
import json
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("This checker requires assertions.")

BASE = Path(__file__).resolve().parent


def matrix(packed):
    """Check with exact rational Schur complements in descending pivot order."""
    n = (isqrt(1 + 8*len(packed)) - 1)//2
    assert len(packed) == n*(n+1)//2
    A = [[0]*n for _ in range(n)]
    entries = iter(packed)
    for i in range(n):
        for j in range(i+1):
            v = next(entries)
            assert type(v) is int
            A[i][j] = A[j][i] = v
    B = [[F(v) for v in row] for row in A]
    while B:
        ids = list(range(len(B)))
        p = max(ids, key=lambda i:B[i][i])
        if B[p][p] <= 0:
            assert all(not any(row) for row in B)
            break
        ids.remove(p)
        B = [[B[i][j] - B[i][p]*B[p][j]/B[p][p] for j in ids] for i in ids]
    return A


@cache
def subsets(n, k):
    return tuple(sorted(combinations(range(n), k), key=lambda t:sum(1<<i for i in t)))


@cache
def decode(n, k, mask):
    sets = subsets(n, k)
    assert 0 <= mask < 2**len(sets)
    return frozenset(s for h,s in enumerate(sets) if mask & (1<<h))


def move(edges, perm):
    return tuple(sorted(tuple(sorted(perm[i] for i in e)) for e in edges))


@cache
def link_name(n, edges, marks):
    """Return number of required clique points, then an isomorphism key."""
    if marks is None:
        support = sorted(set(i for e in edges for i in e))
        names = {i:j for j,i in enumerate(support)}
        edges = frozenset(move(edges, names))
        k = len(support)
        for r in range(k+1):
            if all(any(e in edges for e in combinations(group,2)) for group in combinations(range(k),r)):
                break
        else:
            r = k+1
        return n-k+r-1, (n, min(move(edges,p) for p in permutations(range(k))))
    return 0, (n, min((move(edges,p), move(marks,p)) for p in permutations(range(n))))


@cache
def four_name(classes, triples):
    return min((move(classes,p),move(triples,p)) for p in permutations(range(4)))


def labels(n,k=2):
    return range(2**len(subsets(n,k)))


def completions(universe, fixed):
    free = [e for e in universe if e not in fixed]
    present = [e for e,value in fixed.items() if value]
    for r in range(len(free)+1):
        for extra in combinations(free,r):
            yield frozenset(present+list(extra))


def audit_small(q, d):
    L, M, T = (defaultdict(int) for _ in range(3))
    rho = F(1,q*q+q+1)
    c = F(q,q+1)
    p = c*(1-rho)/(1+rho)
    h0 = q*q*rho
    R = F(37,1000)
    alpha = p*p*(R+rho)**2
    beta = 2*R/((1-R)*(c+p))
    eta = 2*p*rho**2 + (F(8,5)-p)*R**2
    kappa = 0
    assert 0 <= kappa*eta < 1
    e0 = (1-rho)*h0
    s, y, b, u = (d[key] for key in ('scale','gap','variance','partition'))
    assert s > 0 and y > 0 and b >= 0 and u >= 0

    def contribute(n, coeff, fixed=None, marks=None, universal=0):
        # Fixed edges below are NONEDGES. A universal vertex of the actual link
        # contributes an isolated vertex in this representation.
        for graph in completions(subsets(n,2), fixed or {}):
            if marks is None:
                size, name = link_name(n+universal,graph,None)
                if size <= q+1:
                    L[name] += coeff
            else:
                for flags in completions(subsets(n,1),marks):
                    M[link_name(n,graph,flags)[1]] += coeff

    def specify(n,t,mask):
        return {item:item in decode(n,t,mask) for item in subsets(n,t)}

    # Assemble target directly as a sum of elementary moments.
    def constant(x):
        contribute(0, x)
    def density(x):
        constant(x)
        contribute(2,-x,{(0,1):True})
    def same(x):
        contribute(1,x,marks={(0,):True})
    def both(x):
        contribute(2,x,marks={(0,):True,(1,):True})
    def two_color(x):
        contribute(2,x,{(0,1):False},{(0,):True,(1,):False})
    def deviation(x):
        both(x)
        same(-2*rho*x)
        constant(x*rho**2)
    def moment(x,j,inside=True):
        contribute(1+j,x,{(0,i+1):False for i in range(j)},{(0,):inside})
    density(-s)
    both(-s*p)
    constant(s*p)
    contribute(4,s*kappa,{(0,1):False,(2,3):False})
    density(-2*s*kappa*e0)
    constant(s*kappa*e0**2)
    deviation(-s*kappa*alpha-y)
    constant(-c*y)
    same(2*c*y)
    both(-c*y)
    contribute(2,y,{(0,1):False},{(0,):False,(1,):False})
    two_color(-y)
    same(-b*rho)
    both(b)
    two_color(-b*beta)
    contribute(2,d['no_internal'],{(0,1):False},{(0,):True,(1,):True})
    # Expand the three factors directly by multiplying out all 8 terms.
    for i,j,k in product(range(2),repeat=3):
        val = [-F(2,25),1][i]*[h0,-1][j]*[h0,-1][k]
        moment(-u*val,i+j+k,False)
    assert {(g,z) for g,z,x in d['soft']} == set(product(range(8),range(1,8,2)))
    assert len(d['soft'])==32
    for g,z,x in d['soft']:
        assert 0 <= x <= F(3,20)*u
        edges = specify(3,2,g)
        colors = specify(3,1,z)
        contribute(3,-F(73,200)*x,edges,colors)
        edges[0,3] = False
        contribute(4,x,edges,colors)
    code = matrix(d['codegree'])
    assert len(code)==2
    for i,j in product(range(2),repeat=2):
        moment(-code[i][j],1+i+j)

    # Expand products of flags in explicit sets of pairs.
    def block(a,g,col,flags,packed,universal=0,weighted=False):
        A = matrix(packed)
        assert len(A) == len(flags)
        for (i,f),(j,h) in combinations(enumerate(flags),2):
            assert A[i][j] == A[j][i]
        for i,f in enumerate(flags):
            for j in range(i+1):
                n = a
                graph = specify(a,2,g)
                colors = None if col is None else specify(a,1,col)
                for event in (f,flags[j]):
                    count, bits = event[:2]
                    names = list(range(a))+list(range(n,n+count))
                    fresh = [e for e in subsets(a+count,2) if max(e)>=a]
                    assert 0<=bits<2**len(fresh)
                    for t,(x,z) in enumerate(fresh):
                        graph[names[x],names[z]] = (bits >> t)&1
                    if colors is not None:
                        for (t,),value in specify(count,1,event[2]).items():
                            colors[n+t,] = value
                    n += count
                value = -A[i][j]*(1 if i==j else 2)
                contribute(n,value,graph,colors,universal)
                if weighted:
                    contribute(n+1,-value,graph,colors,universal)

    for r,a,g,op,flags,packed in d['link']:
        assert op in ('mass','no')
        block(a,g,None,flags,packed,r,op=='mass')
    for a,g,col,flags,packed in d['marked']:
        block(a,g,col,flags,packed)
    for n,g,x in d['link_extend']:
        for extra in (0,1):
            contribute(n+extra,x*(-1)**extra,specify(n,2,g))
    for n,g,col,x in d['marked_extend']:
        for extra in (0,1):
            contribute(n+extra,x*(-1)**extra,specify(n,2,g),specify(n,1,col))
    for n,g,col,x in d['mass']:
        assert x>=0
        colors = specify(n,1,col)
        graph = specify(n,2,g)
        contribute(n,-R*x,graph,colors)
        colors[n,] = True
        contribute(n+1,x,graph,colors)
    for n,g,x in d['forget_marks']:
        contribute(n,-x,specify(n,2,g))
        contribute(n,x,specify(n,2,g),{})

    bridge = defaultdict(int)
    for m,x in d['link_to_six']:
        bridge[link_name(5,decode(5,2,m),None)[1]] += x
    for g in labels(5):
        name = link_name(5,decode(5,2,g),None)[1]
        if name in bridge:
            contribute(5,-bridge[name],specify(5,2,g))
    four_link, four_six = defaultdict(int),defaultdict(int)
    for g,col,x in d['marked_to_four']:
        contribute(3,-x,specify(3,2,g),specify(3,1,col))
        four_link[decode(3,2,g),decode(3,1,col)] += x
    for tri,x in d['four_to_six']:
        four_six[tri] += x
    for mask,tri in product(labels(4),labels(4,3)):
        classes = decode(4,2,mask)
        edges = decode(4,3,tri)
        if any(set(combinations(t,2)) <= classes for t in edges):
            continue
        marks = frozenset((i-1,) for i in (1,2,3) if (0,i) in classes)
        link = frozenset((i-1,j-1) for i,j in combinations((1,2,3),2) if (0,i,j) not in edges)
        bad = {(0,1),(0,2)} <= classes and (1,2) not in classes
        T[four_name(classes,edges)] += four_six[tri]+four_link[link,marks]+bad*(d['transitive']-y)
    print('q =',q,'gap =',F(y,s),'kappa*eta =',kappa*eta,flush=True)
    for name,group in zip(('L','M','T'),(L,M,T)):
        assess(name,group.values())
    return bridge, four_six


def assess(name,values):
    print(name,'count',len(values),'zero',sum(v==0 for v in values),
          'negative',sum(v<0 for v in values),flush=True)
    assert min(values)>=0


def orbits():
    """Build components generated by the five adjacent transpositions."""
    triples = subsets(6,3)
    generators = []
    for i in range(5):
        swap = list(range(6))
        swap[i],swap[i+1] = i+1,i
        old = [1<<triples.index(t) for t in triples if i in t and i+1 not in t]
        new = [1<<triples.index(move([t],swap)[0]) for t in triples if i in t and i+1 not in t]
        generators.append([(a|b,a,b) for a,b in zip(old,new)])
    # At each power of two fill in the orbit of the extra bit.
    mapping = []
    for gen in generators:
        change = {a:b for _,a,b in gen} | {b:a for _,a,b in gen}
        mapping.append(tuple([sum(change.get(1<<k,1<<k) for k in range(j,j+10)
                                     if v&(1<<(k-j))) for v in range(1024)] for j in (0,10)))
    orbit = [-1]*(1<<20)
    count = 0
    for seed,entry in enumerate(orbit):
        if entry != -1:
            continue
        orbit[seed] = count
        queue = [seed]
        for current in queue:
            for lo,hi in mapping:
                neighbor = lo[current%1024] | hi[current//1024]
                if orbit[neighbor] == -1:
                    orbit[neighbor] = count
                    queue.append(neighbor)
                else:
                    assert orbit[neighbor]==count
        assert 720 % len(queue)==0
        count += 1
    assert count==2136 and min(orbit)==0
    return orbit


def flag_index(pattern):
    root = decode(4,3,pattern)
    G = [p for p in permutations(range(4)) if frozenset(move(root,p))==root]
    pair_bits = {e:1<<j for j,e in enumerate(subsets(4,2))}
    def minimum(m):
        return min(sum(pair_bits[e] for e in move(decode(4,2,m),p)) for p in G)
    minimums = [minimum(m) for m in labels(4)]
    return [sorted(set(minimums)).index(v) for v in minimums]


def cut_data(q,d):
    # For each root/extension state, the coefficient depends on four final trials.
    scale = 420**2*100**2
    values = [[0]*(1<<16) for _ in range(16)]
    for r,code,weights,mult in d['cuts']:
        assert mult>=0 and all(type(w) is int and w>=0 for w in weights)
        if code=='all':
            sets = [(0,[])]
        else:
            kind,*args = code
            if kind in ('n3','d4','d5','d6'):
                args = [1,2,3]
            sets = [(0,args)]
            if kind.startswith('d'):
                other = {'d':1,'d2':1,'d3':2,'d4':1,'d5':2,'d6':3}[kind]
                sets.append((args[0],([0]+args[1:])[:other]))
            else:
                assert kind in ('n','n2','n3')
        required = set()
        bounds = []
        for center,clique in sets:
            assert len(set(clique))==len(clique) and set(clique)<=set(range(4))-{center}
            bounds.append(q+1-len(clique))
            for i,j in combinations(clique,2):
                assert tuple(sorted((center,i,j))) in decode(4,3,r)
            for i in clique:
                required.add(tuple(sorted((center,i))))
        allowed = [m for m in labels(4) if required <= decode(4,2,m)]
        assert len(allowed)==len(weights) and min(bounds)>0
        active = [(m,w) for m,w in zip(allowed,weights) if w]
        for last in range(16):
            hits = [bool(last&(1<<i)) for i,_ in sets]
            if len(bounds)==1:
                cost = hits[0] - 1 + F(1,bounds[0])
            else:
                a,b = bounds
                cost = F(2,a*b) - (not any(hits)) - F(int(not hits[0]),b)
            scaled = cost*mult*F(scale,100**2)
            assert scaled.denominator==1
            table = values[last]
            for u,w in active:
                base = r + 16*u
                coef = w*scaled.numerator
                for v,z in active:
                    table[base+1024*v] += coef*z
    return scale,values


def audit_six(q,d,orbit,bridge,four_six):
    scale,cut = cut_data(q,d)
    assert len(d['H'])==8
    A = {tuple(key):matrix(data) for key,data in d['H']}
    indices = {r:flag_index(r) for r in (0,1,3,7,15)}
    assert [1+max(idx) for idx in indices.values()]==[11,20,28,20,11]
    # Precompute the actual triples needed in each event. These directly
    # encode the trials, in contrast to extracting subwords by shifts.
    def bit(i,j,k):
        return 1<<subsets(6,3).index(tuple(sorted((i,j,k))))
    def extension(j):
        return [bit(a,b,j) for a,b in subsets(3,2)]
    def pair(j,k):
        return [bit(0,1,j),bit(0,1,k),bit(0,j,k),bit(1,j,k)]
    def code(m,positions):
        return sum(1<<j for j,b in enumerate(positions) if m&b)
    def state(m,bits):
        return sum(w for b,w in zip(bits,(1,1,3,6)) if m&b)
    link = [bit(0,i+1,j+1) for i,j in subsets(5,2)]
    bridge_value = [bridge.get(link_name(5,decode(5,2,1023-m),None)[1],0) for m in range(1024)]
    first = pair(2,3)
    second = pair(4,5)
    left,right = extension(3),extension(4)
    residual = [0]*2136
    for r,u,v in product(range(16),range(64),range(64)):
        lo = r + 16*u + 1024*v
        offset = -four_six[r]-A['e',int(bool(lo&bit(0,1,2)))][code(lo,left)][code(lo,right)]
        if r in indices:
            lookup = indices[r]
            offset -= A['4',r.bit_count()][lookup[u]][lookup[v]]
        pair_row = A['pair',][state(lo,first)]
        # Only the first two of the final trials affect the marginal or square.
        for suffix in range(4):
            m = lo + (suffix<<16)
            val = scale*(offset + bridge_value[code(m,link)] - pair_row[state(m,second)])
            for last in range(suffix,16,4):
                residual[orbit[lo+last*65536]] += val + cut[last][lo]
    assess('W',residual)
    print('PSD',len(d['link'])+len(d['marked'])+len(d['H'])+1,'cuts',len(d['cuts']),flush=True)


def grouping(q):
    """A second interval proof by ternary splits and dyadic upper roots."""
    c = F(q,q+1)
    m = q*q+q+1
    h0 = F(q*q,m)
    p = F(q*q,m+1)
    rho = F(1,m)
    R = F(37,1000)
    t,ell,b,lam = F(61,200),F(2,25),F(73,200),F(3,20)
    assert 0<rho<R<1 and p*rho<t and 0<ell<t<b<h0<1
    assert p>2*t and p>c*(1-R)**2+2*t*R
    assert rho==(c-p)/(c+p)
    assert t<p
    # Accumulate the function and penalty contributions for each assignment.
    pairs = subsets(3,2)
    for short_bits in range(8):
        near = decode(3,2,short_bits)
        qty = {pair:[0,0] for pair in pairs}
        for center in range(3):
            a,z = sorted(set(range(3))-{center})
            inside = [tuple(sorted((center,i))) in near for i in (a,z)]
            qty[a,z][0] += sum(inside)==1
            qty[a,z][1] += all(inside) and (a,z) not in near
        for pair,(pos,neg) in qty.items():
            assert bool(neg)==(len(near)==2 and pair not in near)
            assert bool(pos)==((len(near)==1 and pair not in near) or
                               (len(near)==2 and pair in near))

    @cache
    def f(x):
        return (x-ell)*(h0-x)**2

    boxes = [(F(0),t,F(0),t,0)]
    leaves = 0
    depth = 0
    while boxes:
        l,x,k,y,d = boxes.pop()
        depth = max(d,depth)
        rad = x*(2*p-x)*y*(2*p-y)
        # sqrt(rad) < (isqrt(floor(2^144 rad))+1)/2^72.
        upper_root = F(1+isqrt((rad.numerator<<144)//rad.denominator),1<<72)
        bound = x+y+(upper_root-x*y)/p
        floor = min(f(x),f(l))+min(f(y),f(k))
        if bound <= t or floor>=lam*max(0,bound-b):
            leaves += 1
            continue
        assert d<30
        if x-l >= y-k:
            delta = (x-l)/3
            boxes.extend((l+i*delta,l+(i+1)*delta,k,y,d+1) for i in range(3))
        else:
            delta = (y-k)/3
            boxes.extend((l,x,k+i*delta,k+(i+1)*delta,d+1) for i in range(3))
    print('Ternary subdivision leaves',leaves,'depth',depth,flush=True)


if __name__ == '__main__':
    q=6
    d=json.loads((BASE/'cert6.json').read_text(encoding='utf-8'))
    assert d['q']==q
    gamma=F(d['variance'],d['scale'])
    delta=F(d['gap'],d['scale'])
    eps=F(1,10**6)
    p,c=F(9,11),F(6,7)
    R=F(37,1000)
    K=(1-R)*(p+c)
    assert p-eps>c*(1-R)**2+F(61,100)*R
    assert delta>0 and 0<=gamma<F(52,1000) and R/K<F(23,1000)
    bound=(1+gamma*R/K)/delta
    assert bound<43 and (1+2*bound)/K<54
    error=(1+2*bound)*eps/K
    coarse=86*error
    tau=error/(F(1,43)-coarse/2)
    assert coarse<F(47,10000) and tau<F(26,10000)
    factor=1/(1-43*tau/2)**3
    low=p*(1-F(1,43**2))-eps-(3*tau**2+tau**3)/2-(bound*eps+p*tau*tau)*factor
    assert low*43**3/6 > 10835
    grouping(q)
    bridge, four_six = audit_small(q,d)
    audit_six(q,d,orbits(),bridge,four_six)
    print("All cross-checks passed.")
