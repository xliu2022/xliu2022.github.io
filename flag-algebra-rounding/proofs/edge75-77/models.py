"""Check the construction, equality hosts and hypotheses for perfect stability."""
from itertools import combinations, permutations, product
from math import comb, factorial, prod

import networkx as nx
import numpy as np
from sage.all import AA, QQ, PolynomialRing

from products import BLOCKS, ROOT


def decimal_floor(x, digits=16):
    value = int((x*10**digits).floor())
    return f'{value//10**digits}.{value%10**digits:0{digits}d}'


def adjacency(case, i, j):
    if case == 75:
        return i == j or (i < 4 and j < 4 and i//2 != j//2)
    if case == 77:
        return (i == j and i < 3) or (i == 3 and j < 2) or (j == 3 and i < 2)
    raise ValueError(case)


def model_weights(info, field, theta):
    polynomials = PolynomialRing(QQ, 'x')
    real = lambda q: polynomials(q.list())(theta)
    if info['case'] == 75:
        x = field(list(map(QQ,info['x'])))
        quartic = polynomials([24,-111,191,-189,84])
        assert quartic(x) == 0
        assert [r for r,m in quartic.roots(AA) if QQ(407)/1000 < r < QQ(409)/1000] == [real(x)]
        density = polynomials([0,0,2520,-9450,15855,-15960,9555,-2520])/256
        assert density(x) == field(list(map(QQ,info['target']))) and density.derivative()(x)==0
        return [x/4]*4 + [(1-x)/2]*2

    a, a2, b, c = [field(list(map(QQ,row))) for row in info['class_weights']]
    assert a == a2 and 2*a+b+c == 1
    v, w = b/a, c/a
    # The denominator-free stationary system for F(v,w)/(2+v+w)^7.
    ring = PolynomialRing(QQ,names=('v','w'))
    V,W = ring.gens()
    F = 210*(2*V**3*W**2+2*V**2*W**3+V**4+4*V**3*W+3*V**2*W+V**2+V)
    G = (2+V+W)*F.derivative(V)-7*F
    H = (2+V+W)*F.derivative(W)-7*F
    assert G(v,w) == H(v,w) == 0
    resultant = G.resultant(H,W).univariate_polynomial()
    assert [z for z,m in resultant.roots(AA) if QQ(1547)/1000 < z < QQ(1548)/1000] == [real(v)]
    ratio = polynomials([125,422,1862,3926,-112,-5542,422,2792,-1327,168])
    assert ratio.is_irreducible() and ratio(v)==0
    one = PolynomialRing(field,'s')
    gu = sum(field(k)*v**i*one.gen()**j for (i,j),k in G.dict().items())
    hu = sum(field(k)*v**i*one.gen()**j for (i,j),k in H.dict().items())
    assert gu.gcd(hu).monic() == one.gen()-w and QQ(132)/1000 < real(w) < QQ(133)/1000
    assert F(v,w)/(2+v+w)**7 == field(list(map(QQ,info['target'])))
    return [a,a,b,c]


def occupancy(n,m):
    for bars in combinations(range(n+m-1),m-1):
        ends = (-1,*bars,n+m-1)
        yield tuple(j-i-1 for i,j in zip(ends,ends[1:]))


def edge_mask(case, groups):
    return sum(1 << (comb(j,2)+i) for j in range(len(groups)) for i in range(j)
               if adjacency(case,groups[i],groups[j]))


def construction(info, field, weights, names):
    case = info['case']
    m = len(weights)
    # This uses class occupancies only, independent of the flag-product enumeration.
    P = field(0)
    for occ in occupancy(7,m):
        groups = [i for i,s in enumerate(occ) for _ in range(s)]
        if edge_mask(case,groups).bit_count() == case%10:
            coefficient = factorial(7)//prod(factorial(s) for s in occ)
            P += coefficient*prod(a**s for a,s in zip(weights,occ))
    assert P == field(list(map(QQ,info['target']))) and sum(weights)==1

    def signature(g):
        return tuple(sorted(d for _,d in g.degree()))
    candidates = {}
    for i in info['eq']:
        graph = nx.from_graph6_bytes(names[i].encode())
        candidates.setdefault(signature(graph),[]).append((i,graph))
    seen = set()
    for occ in occupancy(8,m):
        groups = [i for i,s in enumerate(occ) for _ in range(s)]
        g = nx.Graph()
        g.add_nodes_from(range(8))
        g.add_edges_from((i,j) for i,j in combinations(g,2) if adjacency(case,groups[i],groups[j]))
        h, = [i for i,other in candidates.get(signature(g),[]) if nx.is_isomorphic(g,other)]
        seen.add(h)
    assert sorted(seen) == info['eq']


def flag_vector(case, block, colors, weights):
    t = len(colors)
    assert t == block['t'] and edge_mask(case,colors) == block['root']
    vector = [weights[0].parent()(0)]*block['n']
    for added in product(range(len(weights)),repeat=(8-t)//2):
        raw = edge_mask(case,colors+added) >> comb(t,2)
        vector[block['flag'][raw]] += prod(weights[c] for c in added)
    assert sum(vector) == 1
    return vector


def check_kernel(b, probs, bases, info, field):
    spec = bases[b]
    i, = spec['pivot']
    free, absent = spec['free'], spec['absent']
    assert sorted([i]+free+absent) == list(range(len(probs))) and len(probs)==spec['n']
    row, = spec['solve']
    assert len(row)==len(free) and all(probs[h]==0 for h in absent)
    for h,cs in zip(free,row):
        assert probs[h]+probs[i]*field(list(map(QQ,cs))) == 0
    assert all(block!=b for block,_,_ in info['coordinates'])
    # E has an identity minor formed by the free and absent flag indices;
    # the middle Gram factor has a strictly positive identity summand.
    return spec['n']-1


def verify_stability(folder,info,bases,field,theta):
    case = info['case']
    weights = model_weights(info,field,theta)
    real = lambda q: PolynomialRing(QQ,'x')(q.list())(theta)
    assert all(real(a)>0 for a in weights)
    names = (ROOT/'hosts.g6').read_text().splitlines()
    construction(info,field,weights,names)
    colors = (0,2,4,3) if case==75 else (0,3,3,3)
    root = edge_mask(case,colors)
    rooted, = [b for b,meta in enumerate(BLOCKS) if meta['t']==4 and meta['root']==root]
    empty, = [b for b,meta in enumerate(BLOCKS) if meta['t']==0]
    m = len(weights)
    autos = [s for s in permutations(range(m)) if all(adjacency(case,i,j)==adjacency(case,s[i],s[j])
             for i in range(m) for j in range(m))]
    assignments = {c for c in product(range(m),repeat=4) if edge_mask(case,c)==root}
    assert assignments == {tuple(s[c] for c in colors) for s in autos}
    profiles = [sum(1<<k for k,h in enumerate(colors) if adjacency(case,i,h)) for i in range(m)]
    assert len(set(profiles))==m

    z = flag_vector(case,BLOCKS[empty],(),weights)
    w = flag_vector(case,BLOCKS[rooted],colors,weights)
    assert all(flag_vector(case,BLOCKS[rooted],c,weights)==w for c in assignments)
    flag_profiles = {}
    for raw,flag in enumerate(BLOCKS[rooted]['flag']):
        pair = tuple(sorted((raw & 15,(raw>>4)&15)))
        assert flag_profiles.setdefault(flag,pair)==pair
    for q,a in zip(profiles,weights):
        assert sum(v*flag_profiles[i].count(q)/2 for i,v in enumerate(w)) == a
    er = check_kernel(empty,z,bases,info,field)
    rr = check_kernel(rooted,w,bases,info,field)
    h = z[BLOCKS[empty]['flag'][root]]
    assert h == (96*weights[0]**3*sum(weights[4:]) if case==75 else 8*weights[0]*weights[3]**3)
    assert real(h)>0
    loss = QQ(2)**info['reserve_exponents'][empty]*h**2/(1-2*h+len(z)*h**2)
    assert real(loss)>0
    return dict(lambda_floor=decimal_floor(real(field(list(map(QQ,info['target'])))),25),
                proportions_floor=[decimal_floor(real(a),14) for a in weights],
                root_mask=root,root_type='P3 + K1' if case==75 else 'K1,3',
                template_colourings=len(assignments),neighbourhood_masks=profiles,
                empty_rank=er,root_rank=rr,empty_dimension=len(z),root_dimension=len(w),
                root_density_floor=decimal_floor(real(h)),root_free_loss_floor=decimal_floor(real(loss),38),
                all_zero_hosts_realizable=True, perfect_stability=True)
