"""Rational bounds for relabelling, separation, and the signed pair derivatives."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
import argparse
import json
from detectors import F, bit
from five_parts import H, masks

ONE=Q(1)
HERE=Path(__file__).resolve().parent


def pair_bounds(low,high,t,a,d,eps):
    # Two fixed, correctly labelled core roots; cross edges to the outside have been excluded.
    # Three core witnesses and one outside point give the butterfly contribution.
    results={}
    for i in range(4):
        for j in range(i,4):
            margin=Q(0)
            loss=[[Q(0)]*4 for _ in range(4)]
            for l,r,s in product(range(4),repeat=3):
                _,base=masks((i,j,l,r,s))
                signed=int(base in H)-int((base^1) in H)
                assert signed in [0,1]
                margin+=low[l]*low[r]*low[s]*signed
                for code in (1,2,3):
                    other=base^(bit(0,2) if code&1 else 0)^(bit(1,2) if code&2 else 0)
                    diff=signed-int(other in H)+int((other^1) in H)
                    wt=high[r]*high[s] if diff>=0 else low[r]*low[s]
                    loss[l][code]+=wt*diff
            charge=[max(Q(0),*(row[z] for row in loss)) for z in [1,2,3]]
            slope=max(charge[0]+charge[1],charge[2])
            # Two or more affected witnesses: at most 4*C(k,2) beyond the linear term.
            b=margin-3*slope*d-48*a*d*d-3*a*eps
            f=24*a*a*d*d+6*a*a*eps
            gap=4*t*b-f
            results[f'{i}{j}']=gap
            assert b>0
    return results


def pure_tree_check():
    # In the core, even if xy is toggled, errors only at xz,yz cannot create F.
    for colours in product(range(4),repeat=6):
        _,g=masks(colours)
        for code in range(8):
            other=g^(1 if code&1 else 0)^(bit(0,2) if code&2 else 0)^(bit(1,2) if code&4 else 0)
            assert other not in F


def verify(rooted):
    bounds=rooted['bounds_per_100000']
    lo=[Q(i,100000) for i,_ in bounds]
    hi=[Q(i,100000) for _,i in bounds]
    gap,cross,rate=[Q(rooted[x]) for x in ['nonstandard_gap','crossing_rate','distance_rate']]
    near=list(map(Q,rooted['near_corner_rates']))
    e=Q(3,100000)
    # If only one of the five non-root pairs is wrong, the two five-vertex edge
    # counts have opposite parity. All five-vertex deletions of F have even edge count.
    budget=10*e
    v=budget/rate
    small=Q(11,100)
    m=min(lo[:4])
    assert v/m<small*(1-small)
    delta=v/(1-small)
    P=(1-delta/m)**3
    assert P>budget/gap
    # Improve the probability of seeing the rounded deterministic control
    # by inspecting its four adjacent Bernstein controls.
    for _ in range(6):
        u=budget/(P*min(near))
        assert u<m
        P=Q(int(max(P,(1-u/m)**3)*10**8),10**8)
    Dstd=[budget/(P*near[0])]+[budget/(P*min(cross,n)) for n in near[1:]]
    code_distance=min(lo[2]+lo[3],sum(lo[:4])-max(hi[:4]))
    beta=e/(code_distance-delta)
    assert max(Dstd)+delta+beta<code_distance
    # After relabelling, almost every vertex moves less than Dstd+beta from its own row.
    Dcore=max(Dstd[1:])+beta; Douter=Dstd[0]+beta
    low=[v-beta for v in lo[:4]];high=[v+beta for v in hi[:4]]
    tmin=lo[4]-beta;amax=1-tmin
    h=[]
    for i in range(4):
        k,l=[j for j in range(4) if i//2!=j//2]
        h.append(12*low[i]*low[i^1]**2*(low[k]+low[l])+6*(low[k]*low[l])**2)
    cut=min(h)-4*Dcore-4*(1+amax**3)*Douter-6*amax**2*e
    assert cut>0
    pure_tree_check()
    rows=pair_bounds(low,high,tmin,amax,Dcore,e)
    assert min(rows.values())>0
    return dict(edit_limit=str(e),corner_probability_lower=str(P),maximum_core_degree=float(Dcore),
                maximum_outer_degree=float(Douter),relabel_mass_upper=float(beta),
                cross_margin_lower=float(cut),core_margin_lower=float(min(rows.values())),
                core_margin_lower_rational=str(Q((min(rows.values())*10**8).__floor__(),10**8)))
