"""Verify vertex and pair optimality throughout the full admissible mass region."""
from fractions import Fraction as Q
from itertools import product
from math import prod,isqrt
from pathlib import Path
import argparse
import json
import numpy as np

from detectors import bit
from five_parts import H,masks
from rooted import coefficients
from mass_boxes import S,cover,ceil_div
from basin import pure_tree_check
from cut_witness import counting_tables, detection_margin


def minimal_rows(array):
    """Every discarded row dominates a kept row coordinate by coordinate."""
    rows=np.unique(array,axis=0)
    keep=[]
    for row in rows[np.argsort(rows.sum(axis=1))]:
        if not keep or not np.all(row>=np.asarray(keep),axis=1).any():
            keep.append(row)
    return np.asarray(keep,dtype=np.int64)


def prepare():
    C,den,occ,grid,ids,erased,deg,nterms=coefficients()
    standard=[C[0]]+[C[j,erased] for j in ids]
    groups=[];cross=[]
    for j in range(len(grid)):
        for i,v in enumerate(standard):
            difference=v-C[j]
            groups.append(minimal_rows(difference))
            if i and j==ids[i-1]:
                assert (difference[deg==0]==0).all()
                cross.append(minimal_rows(difference[deg>0]*(60//deg[deg>0])[:,None]))
    def pack(rows):
        starts=np.cumsum([0]+[len(x) for x in rows[:-1]])
        a=np.vstack(rows)
        return starts,np.maximum(a,0),np.minimum(a,0)
    corners=[0]+ids
    grid=np.array(grid,dtype=np.int64)
    steps=np.abs(grid[:,None]-grid[corners])
    changes=np.zeros((4,4,4,4,4,4),dtype=np.int64)
    for i,j,l,r,s in product(range(4),repeat=5):
        _,g=masks((i,j,l,r,s))
        sign=int(g in H)-int((g^1) in H)
        assert sign in [0,1]
        for b in (1,2,3):
            h=g^(bit(0,2) if b&1 else 0)^(bit(1,2) if b&2 else 0)
            changes[i,j,l,b,r,s]=sign-int(h in H)+int((h^1) in H)
    return den,occ,pack(groups),pack(cross),steps,changes


def lower_control_bounds(bundle,lo,hi):
    den,occ,groups,cross,steps,_=bundle
    scale=10**10
    wl=np.array([prod(x**p for x,p in zip(lo,c))*scale//S**5 for c in occ],dtype='i8')
    wh=np.array([ceil_div(prod(x**p for x,p in zip(hi,c))*scale,S**5) for c in occ],dtype='i8')
    assert (wl<=wh).all() and (wl>=0).all()
    def minimum(pack):
        starts,pos,neg=pack
        assert (int(pos.max())-int(neg.min()))*int(wh.max())*len(occ)<2**63
        return np.minimum.reduceat(pos@wl+neg@wh,starts)
    g=minimum(groups).reshape(256,5).max(axis=1)//(den*(scale//S))
    c=[Q(int(x)*S,den*scale*12*hi[4]) for x in minimum(cross)]
    non=steps.sum(axis=2).min(axis=1)>0
    gap=Q(int(g[non].min()),S)
    weighted=steps@np.array(hi[:4],dtype='i8')   # upper 3*S times distance
    assert weighted.max()<7*S and (g[non]>0).all()
    assert 3*S*int(np.abs(g).max())<2**63
    slope=Q(int((3*g[non]*S//weighted[non].min(axis=1)).min()),S)
    rates=[]
    for i in range(5):
        nsteps=steps[:,i].sum(axis=1)
        vals=[]
        for k in (1,2,3):
            use=nsteps==k
            vals.append(Q(int((3*g[use]*S//weighted[use,i]).min()),S))
        rates.append(vals)
    assert min(c)>0 and all(v>0 for row in rates for v in row)
    return gap,slope,c,rates


def round_down(x):return Q((x*S).__floor__(),S)
def round_up(x):return Q((x*S).__ceil__(),S)


def degree_bounds(eps,lo,hi,bundle):
    gap,slope,cross,rates=lower_control_bounds(bundle,lo,hi)
    budget=10*eps;m=Q(min(lo[:4]),S)
    # Each coordinate at an interior control contributes to the nonspecial event.
    v=min(budget/(3*gap),budget/(slope*m))
    assert 0<=v<Q(1,4)
    # Round sqrt(1-4v) down so that eta is an upper bound for min(q,1-q).
    rad=(1-4*v)*S*S
    eta=(1-Q(isqrt(rad.__floor__()),S))/2
    delta=budget/(slope*(1-eta))
    assert delta<m
    special=1-budget/gap
    corner=max(special-4*eta**3,(1-delta/m)**3)
    assert corner>0 and (corner>budget/gap or 4*eta**3<special)
    bounds=[]
    for i,row in enumerate(rates):
        p=round_down(corner)
        for _ in range(6):
            d=min(delta,budget/(p*row[0]))
            assert d<m
            p=round_down(max(p,(1-d/m)**3))
        d=min(delta,budget/(p*row[0]))
        mean=3*d/m
        # Discount controls needing >=2 and >=3 further erroneous Bernoulli bits.
        prob=[p,max(0,1-mean**2/2),max(0,1-mean**3/6)]
        k1=row[0];k2=min(k1,row[1]);k3=min(k2,row[2])
        effective=prob[0]*(k1-k2)+prob[1]*(k2-k3)+prob[2]*k3
        d=min(d,budget/effective)
        bounds.append(round_up(d if i==0 else max(d,budget/(p*cross[i-1]))))
    # At a minimum-cost partition, a different assigned label costs more.
    assert max(bounds)+min(delta,max(bounds))<2*m
    return bounds


def positive_pairs(eps,lo,hi,bounds,changes):
    low=[Q(x,S) for x in lo[:4]]
    ain=1-Q(lo[4],S); t=Q(lo[4],S)
    cut=[]
    for i in range(4):
        k,l=[v for v in range(4) if v//2!=i//2]
        rooted=12*low[i]*low[i^1]**2*(low[k]+low[l])+6*(low[k]*low[l])**2
        cut.append(rooted-4*bounds[i+1]-4*(1+ain**3)*bounds[0]-6*ain**2*eps)
    assert min(cut)>0
    xl=np.array(lo[:4],dtype='i8');xh=np.array(hi[:4],dtype='i8')
    assert (16*int(np.abs(changes).max())*int(xh.max())**2)<2**63
    charges=(np.maximum(changes,0)*(xh[:,None]*xh)+np.minimum(changes,0)*(xl[:,None]*xl)).sum(axis=(-1,-2)).max(axis=2)
    core=[]
    for i in range(4):
        for j in range(i,4):
            if i==j:
                ideal=3*low[i^1]**2*sum(low[k] for k in range(4) if k//2!=i//2)
            elif i//2==j//2:
                ideal=6*low[i]*low[j]*sum(low[k] for k in range(4) if k//2!=i//2)
            else:
                ideal=3*(low[i]*low[i^1]**2+low[j]*low[j^1]**2)
            x,y=bounds[i+1],bounds[j+1]
            one,two,both=[Q(max(0,int(v)),S*S) for v in charges[i,j,1:]]
            cost=one*x+two*y+max(0,both-one-two)*min(x,y)
            butterfly=ideal-3*cost-12*ain*(x+y)**2-3*ain*eps
            spur=6*ain**2*((x+y)**2+eps)
            assert butterfly>0
            core.append(4*t*butterfly-spur)
    assert min(core)>0
    return min(cut),min(core)


def verify(fine=False):
    eps=Q(3,100000)
    pure_tree_check()
    bundle=prepare()
    tested,boxes=cover(int(eps*S),320 if fine else 256,fine)
    if not fine:assert tested==5781 and len(boxes)==1534
    assert boxes
    witnesses=counting_tables()
    detect=Q(100)
    min_cut=Q(1);min_core=Q(1);outer=Q(0);core=Q(0)
    for box,lo,hi in boxes:
        assert box[0][0]>S//2 and min(lo)>0
        bounds=degree_bounds(eps,lo,hi,bundle)
        detect=min(detect,detection_margin(witnesses,lo,hi,bounds,eps,S))
        cut,inside=positive_pairs(eps,lo,hi,bounds,bundle[-1])
        min_cut=min(min_cut,cut);min_core=min(min_core,inside)
        core=max(core,max(bounds[1:]));outer=max(outer,bounds[0])
    assert detect>1
    return dict(entrance=str(eps),boxes_tested=tested,admissible_boxes=len(boxes),
                a_lower=str(Q(min(box[0][0] for box,_,_ in boxes),S)),
                a_upper=str(Q(max(box[0][1] for box,_,_ in boxes),S)),
                core_degree_upper=str(core),outside_degree_upper=str(outer),
                cross_pair_margin_lower=str(round_down(min_cut)),
                internal_pair_margin_lower=str(round_down(min_core)),
                detector_per_edit_lower=str(round_down(detect)))


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--save',type=Path)
    ap.add_argument('--fine',action='store_true');a=ap.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    report=verify(a.fine)
    print(json.dumps(report,indent=2))
    if a.save:a.save.write_text(json.dumps(report,indent=2)+'\n')
