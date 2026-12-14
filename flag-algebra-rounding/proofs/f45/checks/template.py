"""Finite, integer audit. Uses only the Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
import argparse, json, math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT / 'prior'
BASE = [[int(x) for x in row] for row in (OLD/'source/base45.txt').read_text().splitlines()[1:]]
R = (1, 9, 19, 0, 6, 2)
TEMPLATE = json.loads((ROOT/'certificates/template_data.json').read_text())
LABELS = sorted(TEMPLATE['forbidden_prime_graphs'])
TARGET = TEMPLATE['template']['F45_edges']

def bit(i, j):
    lo, hi = sorted((i, j))
    return 1 << (hi*(hi-1)//2+lo)

def induced(matrix, order):
    return sum(bit(i,j) for i,j in combinations(range(len(order)),2) if matrix[order[i]][order[j]])

def graph6(word):
    n = ord(word[0])-63
    return sum(((ord(word[1+i//6])-63) >> (5-i%6) & 1) << i for i in range(math.comb(n,2)))

def iso_masks(edges,n):
    return {sum(bit(p[i],p[j]) for i,j in edges) for p in permutations(range(n))}

def is_prime(edges):
    pairs={frozenset(pair) for pair in edges}
    return not any(all(len({frozenset((v,u)) in pairs for u in s})==1 for v in set(range(6))-set(s))
                   for k in range(2,6) for s in combinations(range(6),k))

def six_lookup():
    lookup = bytearray(1<<15)
    for k,edges in enumerate([TARGET]+[TEMPLATE['forbidden_prime_graphs'][name]['edges'] for name in LABELS],1):
        assert is_prime(edges)
        for code in iso_masks(edges,6):
            assert not lookup[code]
            lookup[code]=k
    return lookup

def audit(args):
    n=len(BASE)
    names=TEMPLATE['template']['vertices']
    listed={frozenset(e) for e in TEMPLATE['template']['edges']}
    assert all(BASE[i][j]==(frozenset((names[i],names[j])) in listed) for i in range(n) for j in range(n))
    given=json.loads((OLD/'source/targets.json').read_text())['45']
    target_masks=iso_masks(TARGET,6)
    assert induced(BASE,R) in target_masks and sum(bit(int(u),int(v)) for u,v in given) in target_masks
    distinguishing={(i,j):{k for k in range(n) if k not in (i,j) and BASE[k][i]!=BASE[k][j]} for i,j in combinations(range(n),2)}
    pairs=[p for p,w in distinguishing.items() if not w.intersection(R)]
    singles=sorted(set(range(n))-set(v for p in pairs for v in p))
    witnesses=[distinguishing[p].intersection(singles) for p in pairs]
    covers=[c for c in combinations(singles,2) if all(w.intersection(c) for w in witnesses)]
    assert not set.intersection(*witnesses) and len(pairs)==6 and len(singles)==15 and len(covers)==4
    assert all(a&b for a,b in combinations(witnesses,2))
    # Prove transitivity on all ordered F45 embeddings by the old graph's validated permutations.
    gens=[list(map(int,row.split())) for row in (OLD/'source/gens45.txt').read_text().splitlines()[1:]]
    for g in gens:
        assert sorted(g)==list(range(n)) and all(BASE[g[i]][g[j]]==BASE[i][j] for i,j in combinations(range(n),2))
    orbit={R};queue=[R]
    for t in queue:
        for g in gens:
            a=tuple(g[i] for i in t)
            if a not in orbit:orbit.add(a);queue.append(a)
    copies={tuple(sorted(t)) for t in orbit}
    expected={tuple(map(int,r.split())) for r in (OLD/'source/sets45.tsv').read_text().splitlines()}
    assert copies==expected and len(copies)==25920 and len(orbit)==2*len(copies)
    masks8={}
    for r in (OLD/'source/marker45.tsv').read_text().splitlines():
        h,count,good,*_=r.split()
        if int(good):
            assert count==good
            g8=graph6(h)
            edges=[p for p in combinations(range(8),2) if g8&bit(*p)]
            for m in iso_masks(edges,8):
                assert m not in masks8
                masks8[m]=h
    augmented={','.join(map(str,c)):masks8[induced(BASE,(*R,*c))] for c in covers}
    lookup=six_lookup()
    if args.cache:(args.cache/'types6.bin').write_bytes(lookup)
    # Recount from disk-independent graph construction every original copy
    # and all edge edits on orbit representatives. Orbit transitivity on
    # ordered adjacent and nonadjacent pairs follows from the same generators.
    flips={}
    for pair in [(0,6),(0,7)]:
        seen={pair};todo=[pair]
        for t in todo:
            for g in gens:
                u=tuple(sorted(g[i] for i in t))
                if u not in seen:seen.add(u);todo.append(u)
        assert seen=={p for p in combinations(range(n),2) if BASE[p[0]][p[1]]==BASE[pair[0]][pair[1]]}
        freq=Counter()
        for ext in combinations(set(range(n))-set(pair),4):
            g=induced(BASE,(*pair,*ext))
            freq[lookup[g^1]]+=1;freq[lookup[g]]-=1
        flips[str(pair)]={'F45_change':freq[1],'detectors':{key:freq[i+2] for i,key in enumerate(LABELS)}}
        channel='missing' if BASE[pair[0]][pair[1]] else 'extra'
        assert all(freq[i+2]==TEMPLATE['forbidden_prime_graphs'][key][channel] for i,key in enumerate(LABELS))
    counts=Counter(lookup[induced(BASE,s)] for s in combinations(range(n),6))
    assert counts[1]==25920 and set(counts)=={0,1}
    mat={f'{i},{j}': ''.join(str(BASE[x][y]) for x in pairs[i] for y in pairs[j]) for i,j in combinations(range(6),2)}
    result=dict(ordered_root=R,orbit_size=len(orbit),F45_copies=len(expected),pairs=pairs,singleton_witnesses=[sorted(x) for x in witnesses],
                covers=covers,augmented_markers=augmented,common_witnesses=dict(sorted(Counter(len(a&b) for a,b in combinations(witnesses,2)).items())),
                mixed_matrices=mat,flips=flips,recursive_density=str(F(720*counts[1],n**6-n)))
    print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path);audit(p.parse_args())
