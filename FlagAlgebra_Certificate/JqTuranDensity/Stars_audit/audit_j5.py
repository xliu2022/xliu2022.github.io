"""Independent spot checks for Section 4. Standard library. No verifier imports."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb
import json
from pathlib import Path


if not __debug__: raise RuntimeError('Requires assertions')

def plane():
    # Affine points 3x+y, ideal points 9+s for slope s, 12 for vertical.
    lines = [frozenset([9+s] + [3*x+(s*x+b)%3 for x in range(3)])
             for s in range(3) for b in range(3)]
    lines += [frozenset([12]+[3*x+y for y in range(3)]) for x in range(3)]
    lines += [frozenset(range(9,13))]
    choices = [[j for j,L in enumerate(lines) if i in L] for i in range(13)]
    assert all(len(t)==4 for t in choices)
    pairs = {pair:L for L in lines for pair in combinations(sorted(L),2)}
    assert len(pairs)==78
    triples = {frozenset(t) for t in combinations(range(13),3)
               if all(not set(t)<=L for L in lines)}
    frames = {frozenset(t) for t in combinations(range(13),4)
              if all(frozenset(z) in triples for z in combinations(t,3))}
    assert len(frames)==len(triples)==234
    inverse = {}
    swaps = {}
    for A in frames:
        sides = [pairs[k] for k in combinations(sorted(A),2)]
        codes = [tuple(i in L for L in sides) for i in range(13)]
        assert len(set(codes))==13
        diag = frozenset(i for i,c in enumerate(codes) if sum(c)==2)
        assert diag in triples and diag not in inverse
        inverse[diag] = A
        for i,c in enumerate(codes):
            J = [j for j in A if (A-{j})|{i} in frames]
            assert len(J)=={1:2,2:0,3:1}[sum(c)]
            swaps[A,i]=J
    total=0
    for diag,A in inverse.items():
        for i in range(13):
            if len(swaps[A,i])!=2:
                continue
            for j in swaps[A,i]:
                new = (A-{j})|{i}
                # Old slot and displaced point uniquely determined.
                assert new-inverse[diag]=={i} and inverse[diag]-new=={j}
                assert i in swaps[new,j] and any(swaps[new,x] for x in diag)
                total+=1
    print('templates, frames, diagonal reversals',len(triples),len(frames),total)
    return choices


def line_counts(choices):
    # Direct enumeration. Choosing L adds the number already on L to C.
    use=[0]*13
    use[choices[0][0]]=1
    counts=[0]*79
    def visit(i,c):
        if i==12:
            for L in choices[i]:
                counts[c+use[L]]+=1
            return
        for L in choices[i]:
            n=use[L]
            use[L]=n+1
            visit(i+1,c+n)
            use[L]=n
    visit(1,0)
    assert sum(counts)==4**12 and sum(counts[7:])==2604550
    assert counts[14]==0 and sum(counts[16:])==0
    print('counts for C=0,...,15',counts[:16])


def six_positions():
    # Independent Burnside count on all 20 triples.
    sets=set(map(frozenset,combinations(range(6),3)))
    total=0
    for p in permutations(range(6)):
        unseen=sets.copy()
        cycles=0
        while unseen:
            a=next(iter(unseen))
            cycles+=1
            while a in unseen:
                unseen.remove(a)
                a=frozenset(p[i] for i in a)
        total+=2**cycles
    assert total==2136*720
    print('six-point orbits',total//720)
    # Direct comparison of selectors with bit tests in check_frame.py 347-360.
    # These indicator conditions use only the first 16 bits.
    selectors=Counter()
    for t in range(2**16):
        def E(i,j,k):
            return bool(t & (1 << (comb(k,3)+comb(j,2)+i)))
        def R(i,j):
            return not E(0,i,j) and not E(1,i,j)
        def B(i):
            return E(0,1,i) and R(2,i)
        root, u, v=t%16,(t//16)%64,t//1024
        pivot = E(0,1,2) and B(3) and B(4)
        ball = pivot and B(5)
        assert pivot==(root==3 and u%8==1)
        assert ball==(root==3 and u%8==1 and v%8==1)
        assert R(3,4)==(u&24==0)
        assert E(2,3,4)==bool(u&32) and E(2,3,5)==bool(v&32)
        selectors['ball']+=ball
        selectors['pivot']+=pivot
    print('selector counts before last four bits',dict(selectors))


def ratios():
    c=json.loads((Path(__file__).resolve().parents[1]/'Stars/Flag/q3/cert3.json').read_text())
    delta=Q(c['gap'],c['scale'])
    gamma=Q(c['partition'],c['scale'])
    assert delta==Q(234877063077,100000000000000)
    assert gamma==Q(44928741384423031206086515351315350990392903,497091024519199492776410380000000000000000000)
    eta=2*Q(9,14)*Q(1,13)**2+(Q(8,5)-Q(9,14))*Q(113,1000)**2
    assert 40*delta>gamma>0 and 1>6*eta
    print('1-6 eta and 40 delta-gamma',1-6*eta,40*delta-gamma)
    lin=Q('.338')+10830*Q('.000052')+Q(335**2,4*(14*10830-2220))
    h=Q('2.6')
    rhs=Q('2.18')/Q('.422')+Q('.0074')+1200*h/(4*8460/Q('.422'))
    assert lin<Q('1.09') and rhs<Q('5.213')<3*h-Q(3,8)*h*h
    print('linear and external upper bounds',lin,rhs)


if __name__=='__main__':
    ratios()
    six_positions()
    line_counts(plane())
