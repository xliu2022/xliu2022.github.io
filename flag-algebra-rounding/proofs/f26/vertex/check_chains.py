"""Recompute every nested cubic polarization by its seven-term difference formula."""
from collections import defaultdict
from itertools import combinations, permutations
from pathlib import Path
from hashlib import sha256
from math import ceil
from fractions import Fraction as F
import argparse, numpy as np
from root_enumeration import HERE,LABELS
from caps import upper_sqrt


def evaluate(poly,d):
    A=np.zeros((4,)*10+(6,),dtype=np.int32)
    for k,w in poly.items():A[k]=[u*d**(3-sum(k)) for u in w]
    # The input is a power polynomial, with total degree at most three.
    for i in range(10):
        a=A.swapaxes(i,0);z=[a[0]]
        for t in range(1,d+1):z.append(((a[3]*t+a[2])*t+a[1])*t+a[0])
        A=np.stack(z,axis=0).swapaxes(0,i)
    return A.reshape((d+1)**10,6)


def run(directory,bands):
    tables=defaultdict(lambda:defaultdict(lambda:[0]*6))
    for row in (HERE/'charges.tsv').read_text().splitlines():
        a,b,i,j,k,mask,_,_,u,jprofit=map(int,row.split());cols=[i,j,k]
        n=max(cols.count(v) for v in cols)-1
        fixed=[v for h,v in enumerate(cols,2) if mask>>h&1]
        other=[v for h,v in enumerate(cols,2) if not mask>>h&1]
        for size in range(len(other)+1):
            for subset in combinations(other,size):
                exp=[0]*10
                for c in fixed+list(subset):exp[c]+=1
                dst=tables[a,b,mask%4][tuple(exp)]
                for ch,w in enumerate((u,jprofit)):dst[2*n+ch]+=(-1)**size*w
    size=4**10
    ids=np.arange(size,dtype=np.int32);pos={}
    for mask in range(1,8):
        d=mask.bit_count();idx=np.zeros(size,dtype=np.int32)
        for j in range(10):
            v=(ids>>(18-2*j))&3
            for h in range(3):
                if mask>>h&1:idx+=(v>h).astype(np.int32)*(d+1)**(9-j)
        pos[mask]=idx
    weights={};maxima={s:np.zeros((size,2),dtype=np.int32) for s in bands}
    for ppm in bands:
        s=F(ppm,10**6);w=[]
        for k,ss in ((1,3),(2,5),(3,9)):
            v=upper_sqrt(100*s*k/3);w.append(10**6+ceil(10**6*(10*upper_sqrt(s*(ss-F(9,10)))+3*v*v+v**3)))
        weights[ppm]=w
    for poly in tables.values():
        # Horner intermediates are bounded by sum of absolute power coefficients times 3^3.
        assert max(sum(abs(v[i]) for v in poly.values())*27 for i in range(6))<=2**31//8
        polar=np.zeros((size,6),np.int32)
        for d in (1,2,3):
            tab=evaluate(poly,d)
            for mask,idx in pos.items():
                if mask.bit_count()==d:polar+=(-1)**(3-d)*tab[idx]
        assert min(polar.min(axis=0))>=0
        v=polar.reshape(size,3,2)
        for s,w in weights.items():
            r=sum(v[:,k,:].astype(np.int64)*w[k] for k in range(3))
            np.maximum(maxima[s],(r+359999)//360000,out=maxima[s],casting='unsafe')
    for s,A in maxima.items():
        saved=np.fromfile(directory/f'charge{s}.bin',dtype='<i4').reshape(size,2)
        for j in range(2):
            actual=A[:,j].reshape((4,)*10);out=actual.copy()
            for p in permutations(range(5)):
                if j and set(p[:2])!={0,1}:continue
                axes=[LABELS.index(tuple(sorted((p[i],p[k])))) for i,k in LABELS]
                np.maximum(out,actual.transpose(axes),out=out)
            assert np.array_equal(saved[:,j],out.reshape(size))
        print('PASS independent polarizations',s,sha256(saved.tobytes()).hexdigest(),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('bands',nargs='+',type=int)
    a=p.parse_args();run(a.directory,a.bands)
