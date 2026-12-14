#!/usr/bin/env python3
"""Exact finite checks for F29=C5+K1. Python standard library only.
Usage: python3 f29_check.py [output.json]
Density conventions: p(H) is unlabeled induced probability. E is ordered L1 error.
Root polynomials are UPPER bounds: unspecified internal pairs are dropped.
They are not vertex-rigidity certificates.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json, sys
from pathlib import Path

def adj(i,j):
    return i<5 and j<5 and (i-j)%5 in (1,4)

def target(k):
    pairs=list(combinations(range(k),2)); idx={p:i for i,p in enumerate(pairs)}
    masks={sum(1<<idx[tuple(sorted((p[t],p[(t+1)%5])))] for t in range(5)) for p in permutations(range(k))}
    assert len(masks)=={5:12,6:72}[k]
    return pairs,sorted(masks)

def pair_check(m,k):
    pairs,ms=target(k); out={}
    for i,j in combinations(range(m),2):
        c=Counter()
        for tail in product(range(m),repeat=k-2):
            a=(i,j)+tail
            cross=correct=0
            for h,(u,v) in enumerate(pairs):
                if a[u]!=a[v]:
                    cross|=1<<h
                    if adj(a[u],a[v]): correct|=1<<h
            distinct=len(set(a))==k
            for mask in ms:
                miss=(mask^correct)&cross
                if miss==0: c['correct_distinct' if distinct else 'correct_repeated']+=1
                if miss==1: c['wrong_distinct' if distinct else 'wrong_repeated']+=1
        assert c['wrong_distinct']==c['wrong_repeated']==0, (m,k,i,j,c)
        expected=(24 if m==k==6 else 6 if k==5 and j<5 else 0)
        assert c['correct_distinct']==expected,(m,k,i,j,c)
        out[f'{i},{j}']={t:c[t] for t in ['correct_distinct','correct_repeated','wrong_distinct','wrong_repeated']}
    return out

def root_check(m,k):
    pairs,ms=target(k); lookup=set(ms); result=Counter(); details=Counter()
    for bits in product(range(2),repeat=m):
        d=min(sum(bits[j]!=adj(i,j) for j in range(m) if j!=i) for i in range(m))
        count=0
        for a in combinations(range(m),k-1):
            mask=0
            for h,(u,v) in enumerate(pairs):
                val=bits[a[v-1]] if u==0 else adj(a[u-1],a[v-1])
                if val: mask|=1<<h
            count+=mask in lookup
        if m==k: assert count==int(d==0),(m,k,bits,d,count)
        details[(d,count)]+=1
    return [{'distance':d,'distinct_completions':c,'profiles':n} for (d,c),n in sorted(details.items())]

def root_poly(m,k):
    # Fixed root v; remaining k-1 sampled points have group labels.
    # Factors are x_j*q_j for root neighbors and x_j*(1-q_j) for nonneighbors.
    # Drop all constraints for pairs among the other points that share a group.
    pairs,ms=target(k); roots=[h for h,(u,v) in enumerate(pairs) if u==0]
    terms=Counter(); all_distinct=Counter()
    for a in product(range(m),repeat=k-1):
        cross=correct=0
        for h,(u,v) in enumerate(pairs):
            if u and a[u-1]!=a[v-1]:
                cross|=1<<h
                if adj(a[u-1],a[v-1]): correct|=1<<h
        for mask in ms:
            if (mask^correct)&cross: continue
            pos=[0]*m; neg=[0]*m
            for h,g in zip(roots,a):
                (pos if (mask>>h)&1 else neg)[g]+=1
            key=tuple(pos+neg);terms[key]+=1
            if len(set(a))==k-1: all_distinct[key]+=1
    return {'terms':[{'neighbor_exponents':list(key[:m]),'nonneighbor_exponents':list(key[m:]),'coefficient':n,'distinct_coefficient':all_distinct[key]} for key,n in sorted(terms.items())]}

def hessian_checks():
    q,d=Q(1,26),Q(3,20306); out={}
    for name,a,b,K,r,extra,goal in [('outer',Q(15,100),Q(18,100),720*Q(15,100),3,0,Q(1,5)),('inner',Q(18,100),Q(22,100),1800,2,15,Q(6))]:
        negative=K*a**5*(1/b**2-5*((1/a-1/b)/2)**2)
        positive=30*d*b**4+6*q*(20*b**3*r*b+20*b**4)+extra*q*20*b**3
        margin=negative-positive
        assert margin>goal
        out[name]={'negative_product_bound':str(negative),'positive_remainder_bound':str(positive),'margin':str(margin),'margin_decimal':float(margin)}
    return out

def main():
    out={'pair_checks':{},'root_boolean_checks':{},'root_upper_polynomials':{},'hessian_checks':hessian_checks()}
    for m in (5,6):
        for k in (5,6):
            tag=f'{m}parts_{k}vertices'
            out['pair_checks'][tag]=pair_check(m,k)
            out['root_boolean_checks'][tag]=root_check(m,k)
            out['root_upper_polynomials'][tag]=root_poly(m,k)
    p=Path(sys.argv[1] if len(sys.argv)>1 else 'f29_data.json');p.write_text(json.dumps(out,indent=2)+'\n')
    print('PASS all cross-pair one-defect enumerations, Boolean root checks and exact Hessian bounds')
    print('6-part F29 root:',out['root_boolean_checks']['6parts_6vertices'])
    print('5-part C5 root:',out['root_boolean_checks']['5parts_5vertices'])
    print('Hessian margins:',out['hessian_checks']); print(p)
if __name__=='__main__': main()
