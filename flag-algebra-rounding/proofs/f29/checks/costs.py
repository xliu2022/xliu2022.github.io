"""Exact incidence charges in the fixed-root and distinguished-pair estimates."""
from pathlib import Path
from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import comb,isqrt,factorial,prod
import functools,sys,json
import numpy as np
HERE=Path(__file__).resolve().parent

def sqrtup(a):
    z=10**12;n=isqrt(a.numerator*z*z//a.denominator);return F(n+(n*n*a.denominator<a.numerator*z*z),z)

def mult(x):return factorial(len(x))//prod(factorial(t) for t in Counter(x).values())

def cubics():
    points=np.array(list(product(range(4),repeat=6)));cache={};groups={}
    for line in (HERE/'charges.tsv').read_text().splitlines():
        a,b,c,d,f,h,*val=map(int,line.split());cols=c,d,f;key=cols,h>>2
        if key not in cache:
            v=np.zeros(len(points),dtype='int32')
            for perm in permutations(range(3)):
                mask=np.ones(len(points),dtype=bool)
                for j,col in enumerate(cols):mask&=((points[:,col]>perm[j])==bool(h>>(j+2)&1))
                v+=mask
            cache[key]=mult(cols)*v
        v=groups.setdefault((a,b,h&3),np.zeros((len(points),7),dtype='int32'));v+=cache[key][:,None]*np.array(val,dtype='int32')
    return np.maximum.reduce(list(groups.values()))

@functools.lru_cache(None)
def mixed():
    total=Counter()
    for line in (HERE/'mixed.tsv').read_text().splitlines():
        b,k,m,w,*r=map(int,line.split());C,val=r[:4],r[4];total[(b,k,m,w,*C[:k])]+=mult(C[k:])*F(val,w)
    return {k:max(v for z,v in total.items() if z[1]==k) for k in range(1,5)}

@functools.lru_cache(None)
def free_cost():
    table=Counter()
    for line in (HERE/'disjoint.tsv').read_text().splitlines():
        b,a,c,h,d,f,v=map(int,line.split());table[b,a,c,h]+=v*(1+(d!=f))
    return max(table.values())

def pair(s,e,delta):
    H=F(1,6)+sqrtup(F(5,6)*s);h=F(1,6)-sqrtup(F(5,6)*s)
    r=sqrtup(9*s);b=24*max(h**4,(1-6*sqrtup(F(4,3)*s)-18*s-4*r**3-r**4)/6**4)
    cs={k:v*H**(4-k) for k,v in mixed().items()}
    alpha=F(5,3);T={1:delta+alpha*e/delta};T.update({k:delta**k+(2**k-1)*alpha*e*delta**(k-2) for k in range(2,5)})
    loss=min(12*e,e*(6*free_cost()*H**2+24*T[1]+8*e));gain=b-loss-sum(F(comb(4,k),k+1)*cs[k]*T[k] for k in range(1,5))
    return gain,cs,b
if __name__=='__main__':
    u=cubics();np.savetxt(HERE/'cubic.tsv',u,fmt='%d');print('conditional charge maxima, balanced',u.max(0)/(72*216));print('pair constants',mixed())
    for s,e in [(20,20),(100,100),(300,300),(500,500),(1000,1000)]:
        good=[]
        for d in range(1,161):
            f,cs,b=pair(F(s,10**6),F(e,10**6),F(d,1000));
            if f>0:good.append(d)
        print(s,e,'positive per mille degree',([min(good),max(good)] if good else []),'linear coefficients',float(b),float(cs[1]))
