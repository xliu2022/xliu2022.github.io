"""Verify the tensor Bernstein caps using sampling without replacement by color."""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product
from math import prod,ceil,perm
from pathlib import Path
import json,numpy as np
from caps import HERE,upper_sqrt

def check():
    caps=json.loads((HERE/'caps.json').read_text())
    groups=defaultdict(list);wts={}
    for mass in caps:
        s=F(int(mass),10**6);weights=[]
        for h,v in [(1,3),(2,5),(3,9)]:
            x=upper_sqrt(100*s*h/3)
            weights.append(10**6+ceil(10**6*(10*upper_sqrt(s*(v-F(9,10)))+3*x*x+x**3)))
        wts[mass]=weights
    def falling(x,n):return perm(x,n) if n<=x else 0
    cache={};places=[4**(9-i) for i in range(10)]
    for line in (HERE/'charges.tsv').read_text().splitlines():
        a,b,c,d,f,mask,*vs=map(int,line.split())
        groups[a,b,mask&3].append(((c,d,f),mask>>2,vs))
    maxima={m:np.zeros(4,dtype=np.int64) for m in caps}
    for rows in groups.values():
        A=np.zeros((4**10,3,4),dtype=np.int32)
        for cols,bits,ws in rows:
            key=(cols,bits)
            ns=Counter(cols);cat=max(ns.values())-1
            if key not in cache:
                factors=[]
                for i,n in ns.items():
                    b=sum((bits>>j)&1 for j,c in enumerate(cols) if c==i)
                    nums=[falling(z,b)*falling(3-z,n-b) for z in range(4)]
                    factors.append([(j*places[i],(v if not j else v-nums[0])) for j,v in enumerate(nums)])
                fac=54//prod(perm(3,n) for n in ns.values())
                cache[key]=[(sum(x for x,v in p),fac*prod(v for x,v in p)) for p in product(*factors) if all(v for x,v in p)]
            for idx,z in cache[key]:
                for j,w in enumerate(ws):A[idx,cat,j]+=w*z
        B=A.reshape((4,)*10+(3,4))
        for site in reversed(range(10)):
            v=B.swapaxes(0,site);v[1:]+=v[:1]
        assert A.min()>=0
        for m,weights in wts.items():
            raw=sum(A[:,i,:].astype(np.int64)*w for i,w in enumerate(weights))
            maxima[m]=np.maximum(maxima[m],raw.max(axis=0))
    for m,r in maxima.items():
        assert [F(int(v),54*60*10**9) for v in r]==list(map(F,caps[m]))
    print('PASS independent hypergeometric tensor controls, all four channels and',len(maxima),'mass budgets')
if __name__=='__main__':check()
