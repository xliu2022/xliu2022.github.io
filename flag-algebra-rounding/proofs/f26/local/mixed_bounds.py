"""Exact upper bounds for the signed one- and two-probe losses."""
import argparse,json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial,lcm,isqrt
from pathlib import Path
import numpy as np
from mass_bounds import bern,lattice,tensors,sqrt_up
HERE=Path(__file__).resolve().parent
LABELS=(3,5,9,17,6,10,18,12,20,24)
def bits_wrong(color,p,r):
    return sum(1 for i,z in enumerate((0,r)) if z!=color and ((p>>i)&1)!=int(not (LABELS[z]&LABELS[color])))
def groups():
    rows=defaultdict(lambda:defaultdict(list))
    for line in (HERE/'F26-mixed.tsv').read_text().splitlines():
        a=list(map(int,line.split()));k,j=a[:2];N=2+2*k
        key=tuple(a[2:N]);n=tuple(a[N:N+10]);rows[k,j][key].append((n,*a[N+10:]))
    return rows
def estimates(rows,marked,root,eps,depth):
    d=4-marked
    ns=sorted({r[0] for g in rows.values() for r in g});ids={n:i for i,n in enumerate(ns)}
    if not d:
        cap=Q(0)
        for key,rr in rows.items():
            weight=1
            for i in range(marked):weight*=bits_wrong(*key[2*i:2*i+2],root)
            assert len(rr)==1;cap=max(cap,Q(rr[0][-1],weight))
        return {ppm:str(cap) for ppm in eps}
    norms,_=tensors(ns,d);vecs=[];weights=[]
    controls={}
    for m in range(d+1):
        for h in range(m+1):
            for b in range(d-m+1):
                for t in range(b+1):
                    controls[m,h,b,t]=lattice([[bern(d,(m,h),i)*bern(d,(b,t),j) for j in range(d+1)] for i in range(d+1)],depth)
    den=lcm(*(v.denominator for t in controls.values() for v in t))
    controls={k:np.array([int(z*den) for z in v],dtype='int64') for k,v in controls.items()}
    m=len(next(iter(controls.values())))
    for key,rr in rows.items():
        C=np.zeros((m,len(ns)),dtype='int64')
        for n,a,h,b,t,w in rr:C[:,ids[n]]+=controls[a,h,b,t]*w
        C=np.unique(C,axis=0); weight=1
        for i in range(marked):weight*=bits_wrong(*key[2*i:2*i+2],root)
        assert weight>0
        vecs.append(C);weights.extend([weight]*len(C))
    M=np.concatenate(vecs);weights=np.array(weights,dtype='int64')
    # Bounds on every intermediate product in the exact integer dot products.
    peak=int(abs(M).sum(axis=1).max());sq=[]
    for j in range(1,d+1):
        assert peak**2*int(abs(norms[j]).max())<2**63
        sq.append(((M @ norms[j])*M).sum(axis=1))
    vals=M.sum(axis=1);denoms=[den**2*factorial(j)**2*10**(2*d-j) for j in range(1,d+1)]
    unique_rows=set(zip(map(int,vals),map(int,weights),*(map(int,z) for z in sq)))
    out={}
    for ppm in eps:
        eta=Q(ppm,10**6);res=Q(0)
        for v,w,*squares in unique_rows:
            t=Q(v,den*10**d)+sum(sqrt_up(Q(n,b)*eta**j) for j,(n,b) in enumerate(zip(squares,denoms),1))
            res=max(res,t/w)
        out[ppm]=str(Q(-((-res*10**8)//1),10**8))
    return out
def main(eps,depth):
    return {f'{k}-'+('missing' if j==7 else 'extra'):estimates(g,k,j,eps,depth) for (k,j),g in groups().items()}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--depth',type=int,default=1);p.add_argument('--ppm',nargs='+',type=int,default=[0,16,30,50,75,100,300,647]);a=p.parse_args()
    o=main(a.ppm,a.depth);print(o,flush=True)
    if a.out:a.out.write_text(json.dumps(o,indent=2)+'\n')
