#!/usr/bin/env python3
"""Exact small checks for the F22 local-refinement project.
No external dependencies.  Graph6 input is optional (8-vertex hosts).
This generates coefficients, NOT an SDP certificate or a proof of inducibility.
"""
from fractions import Fraction as Q
from itertools import combinations, product, permutations
from collections import Counter, defaultdict
from math import comb
import argparse, json, sys

# F22 labels in arXiv:2606.00290v4; template colors A,B,C,D = 0,1,2,3.
F = {(0,1),(0,3),(0,4),(1,2),(1,5)}
H = {(0,1),(1,2),(2,3)}
P6 = list(combinations(range(6),2))
R = (Q(1,3),Q(1,6),Q(1,6),Q(1,3))
ROWS = ((None,1,0,0),(1,None,1,0),(0,1,None,1),(0,0,1,None))

def target(i,j):
    if i == j and i in (1,2): return None
    return int(tuple(sorted((i,j))) in H)

def classify(bits):
    # Closest wildcard row; lexicographic tie break. Fix before SDP generation.
    return min(range(4), key=lambda i: (sum(v is not None and v != b for v,b in zip(ROWS[i],bits)),i))

def defect_check():
    counts=Counter(); singles=Counter(); zeros=[]
    for t in product(range(4),repeat=6):
        errors=[(u,v) for u,v in P6 if target(t[u],t[v]) is not None and target(t[u],t[v]) != int((u,v) in F)]
        counts[len(errors)]+=1
        if not errors: zeros.append(t)
        if len(errors)==1:
            u,v=errors[0]
            other=tuple(sum(t[w]==i for w in range(6) if w not in (u,v)) for i in range(4))
            singles[(tuple(sorted((t[u],t[v]))),other)]+=1
    assert len(zeros)==4 and counts[1]==8 and sum(counts.values())==4096
    aut=sum({tuple(sorted((p[u],p[v]))) for u,v in F}==F for p in permutations(range(6)))
    assert aut==8
    assert singles=={((0,2),(0,0,4,0)):4,((1,3),(0,4,0,0)):4}
    A=Q(32,100); B=Q(15,100); C=Q(18,100)
    margins={'AA/DD':360*B**2*A**2,'AB/CD':360*A**3*B,
             'AC/BD':360*A**3*B-360*C**4,'AD':720*A**2*B**2,'BC':180*A**4}
    assert min(margins.values()) == Q('0.82944')
    emax=Q(1,10000); moment=Q(6,1000)
    margin=min(margins.values())-120*moment-360*emax
    assert margin == Q('0.07344')
    uniform_margin=min(margins.values())-420*Q(1,1000)
    assert uniform_margin == Q('0.40944')
    # Conservative upper bound for seed cost of the proposed optimal graphon.
    seed_candidate_bound=4*(Q(167,1000)-Q(1,6))**2+2*Q(167,1000)**6*Q(13,9)
    assert seed_candidate_bound < Q(7,100000)
    assert Q(1,10000) < Q(1,75)**2
    # Exact rational bisection of alpha and conservative enclosure of L.
    lo,hi=Q(1,6),Q(167,1000)
    h=lambda x:4*x**6-6*x+1
    assert h(lo)>0 and h(hi)<0
    for _ in range(70):
        mid=(lo+hi)/2
        if h(mid)>0: lo=mid
        else: hi=mid
    Llo=60*lo**2*(Q(1,2)-hi)**3
    Lhi=60*hi**2*(Q(1,2)-lo)**3
    assert Q('0.061731041963')<Llo<Lhi<Q('0.061731041964')
    return {'automorphism_count':aut,'candidate_density_interval':['0.061731041963','0.061731041964'],'assignments_by_defect_count':dict(sorted(counts.items())), 'zero_defect_assignments':zeros,
            'one_defect_patterns':[{'pair':p,'other_four_counts':k,'multiplicity':m} for (p,k),m in sorted(singles.items())],
            'coefficient_lower_bounds':{k:str(v) for k,v in margins.items()},
            'moment_repair_margin':str(margin),'uniform_repair_margin':str(uniform_margin),
            'candidate_weighted_seed_cost_bound':str(seed_candidate_bound),
            'candidate_weighted_seed_cost_bound_decimal':float(seed_candidate_bound)}

def parse_g6(line):
    line=line.strip()
    if line.startswith('>>graph6<<'): line=line[len('>>graph6<<'):]
    if not line: return None
    n=ord(line[0])-63
    if n<0 or n>62: raise ValueError('only short graph6 supported')
    bits=[]
    for c in line[1:]:
        v=ord(c)-63
        if not 0<=v<=63: raise ValueError('invalid graph6')
        bits.extend((v>>i)&1 for i in range(5,-1,-1))
    if len(bits)<comb(n,2): raise ValueError('truncated graph6')
    adj=[[0]*n for _ in range(n)]; k=0
    for j in range(1,n):
        for i in range(j):
            adj[i][j]=adj[j][i]=bits[k]; k+=1
    return adj

def f22_roots(adj,S):
    deg={v:sum(adj[v][u] for u in S) for v in S}
    if sorted(deg.values()) != [1,1,1,1,3,3]: return ()
    u,v=[i for i in S if deg[i]==3]
    if not adj[u][v]: return ()
    left=[i for i in S if deg[i]==1 and adj[i][u]]
    right=[i for i in S if deg[i]==1 and adj[i][v]]
    roots=[]
    for a,d in product(left,right):
        roots.extend(((a,u,v,d),(d,v,u,a)))
    assert len(roots)==8
    return roots

def seed_coeff(adj,gamma=Q(1),rho=Q(1,10000)):
    """Average over a 6-subset inducing F22, its 8 oriented P4s, and two probes.
    Returns K0, K1 and K1-rho*K0. Valid for an uncolored host of size exactly 8.
    Pair kernel is symmetric, hence the two remaining probes need not be ordered.
    """
    n=len(adj)
    if n!=8: raise ValueError('8-vertex host required')
    k0=Q(0); k1=Q(0); r2=sum(x*x for x in R)
    for S in combinations(range(n),6):
        roots=f22_roots(adj,S)
        if not roots: continue
        k0+=1
        x,y=sorted(set(range(n))-set(S))
        for rt in roots:
            i=classify(tuple(adj[x][u] for u in rt)); j=classify(tuple(adj[y][u] for u in rt))
            t=target(i,j)
            bad=int(t is not None and t != adj[x][y])
            k1+=(Q(bad,2)+gamma*(int(i==j)-R[i]-R[j]+r2))/8
    k0/=comb(n,6); k1/=comb(n,6)
    return k0,k1,k1-rho*k0

def selftest():
    # Eight-vertex induced host: template blow-up with sizes 3,1,1,3.
    t=(0,0,0,1,2,3,3,3)
    adj=[[int(i!=j and target(t[i],t[j])==1) for j in range(8)] for i in range(8)]
    k0,k1,k=seed_coeff(adj)
    assert k0==Q(9,28)
    # A and D remaining: one each. No pair defect; mass kernel = -7/18.
    assert k1==k0*Q(-7,18)
    # The kernel may be negative on individual hosts, though E Psi >= 0.
    for i,row in enumerate(ROWS):
        for bit in (0,1):
            assert classify(tuple(bit if v is None else v for v in row))==i
    return True

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--g6',help='8-vertex graph6 file, or - for stdin');ap.add_argument('--gamma',default='1');ap.add_argument('--rho',default='1/10000')
    args=ap.parse_args(); selftest()
    if not args.g6:
        print(json.dumps(defect_check(),indent=2));return
    f=sys.stdin if args.g6=='-' else open(args.g6)
    try:
        for line in f:
            adj=parse_g6(line)
            if adj is None: continue
            vals=seed_coeff(adj,Q(args.gamma),Q(args.rho))
            print(json.dumps(dict(graph6=line.strip(),K0=str(vals[0]),K1=str(vals[1]),K=str(vals[2]))))
    finally:
        if f is not sys.stdin: f.close()
if __name__=='__main__': main()
