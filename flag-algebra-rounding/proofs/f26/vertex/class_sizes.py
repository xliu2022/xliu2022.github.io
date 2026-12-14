"""Bound both sides of every class-size deviation by standard root comparisons."""
from fractions import Fraction as F
from itertools import combinations,permutations
from functools import lru_cache
from math import comb,ceil
from pathlib import Path
import json
import numpy as np
from uniform import HERE,L,tensor_bound,upper_sqrt

CERT=HERE.parent/'certificates'
def read(name):return json.loads((CERT/(name+'.json')).read_text())
UPPER=F(read('outcome')['upper'])


def determinant(a):
    m=[r[:] for r in a];prev=sgn=1
    for k in range(len(m)-1):
        if m[k][k]==0:
            i=next((j for j in range(k+1,len(m)) if m[j][k]),None)
            if i is None:return 0
            m[i],m[k]=m[k],m[i];sgn*=-1
        pivot=m[k][k]
        for i in range(k+1,len(m)):
            for j in range(k+1,len(m)):
                num=pivot*m[i][j]-m[i][k]*m[k][j];assert num%prev==0
                m[i][j]=num//prev
        prev=pivot
    return sgn*m[-1][-1]


@lru_cache(None)
def model():
    blocks=[set(map(int,s.split())) for s in (HERE.parent/'local/F26-sets.txt').read_text().splitlines()]
    A=np.zeros((10,)*5,dtype=np.int64)
    for b in blocks:
        if 0 in b:
            for c in permutations(b-{0}):A[c]=1
    t,ns=tensor_bound(A,1)
    assert t==F(432,10000)
    # The tangent quadratic coefficient is 10/1000 times the two-index marginal.
    H=A.sum(axis=(2,3,4));H=100*H-10*(H.sum(axis=0)+H.sum(axis=1)[:,None])+H.sum()
    # After the projection, the Hessian contraction coefficient is H / 10000.
    def bound(sign):
        for n in range(1,300):
            m=(sign*H+np.eye(10,dtype=np.int64)*n*100).tolist()
            if all(determinant([r[:k] for r in m[:k]])>0 for k in range(1,11)):
                return F(n,100)
        raise ArithmeticError("quadratic endpoint")
    # sign + gives the magnitude to subtract, sign - the amount to add.
    lower,upper=bound(1),bound(-1)
    err=[]
    for a,b in combinations(range(1,10),2):
        v=np.zeros((10,)*3,dtype=np.int64)
        for block in blocks:
            if {0,a,b}<=block:
                for c in permutations(block-{0,a,b}):v[c]=20
        err.append(tensor_bound(v,1))
    return lower,upper,ns[2:],err


@lru_cache(None)
def setup(ppm):
    s=F(ppm,10**6);down,up,more,err=model()
    cost=max(b+sum(upper_sqrt(z*s**j) for j,z in enumerate(ns,1)) for b,ns in err)
    rem=sum(upper_sqrt(z*s**(j-2)) for j,z in enumerate(more,3))
    tab=json.loads((HERE/'caps.json').read_text());band=min(v for v in map(int,tab) if v>=ppm)
    return down+rem,up+rem,cost,F(tab[str(band)][2])


def coordinates(ppm,e):
    s=F(ppm,10**6)
    kd,ku,m,c=setup(ppm);root=upper_sqrt(F(9,10)*s);h=F(1,10)-root;H=F(1,10)+root
    t=F(23,1000)
    assert e<h*t
    dneg=(UPPER-F(432,10000)+kd*s+m*e)/F(24,100)
    pos=(F(432,10000)-L+H**5*UPPER/(1-e/(h*t))+ku*s+20*c*e+60*e**2)/F(24,100)
    return min(root,dneg),min(root,pos)


def restrict(ppm,e):
    dneg,pos=coordinates(ppm,e)
    return min(90*dneg**2,90*pos**2,10*pos*dneg,F(ppm,10**6))


def run():
    d=F(23,1000);cs=read('mixed');single=read('single-pair')['647']
    margin={ty:F(single[ty])/30-sum(F(comb(4,k),k+1)*F(cs[f'{k}-{ty}']['647'])*d**k for k in range(1,5))
            for ty in ('missing','extra')}
    assert min(margin.values())>0
    rows={}
    for ppm in (30,50,78,100,150,200,250,300,400,500,647):
        e=F(ppm,10**6);found=0
        for lo in range(0,647,5):
            hi=min(647,lo+5);ee=min(e,F(647-lo,10**6))
            s=restrict(hi,ee)
            if s>=F(lo,10**6):found=max(found,s)
        rows[ppm]=ceil(found*10**9)
    return dict(local_gain_per_mark={k:str(v) for k,v in margin.items()},T_quadratic_bounds=list(map(str,model()[:2])),
                e_ppm_to_s_ppb=rows)
if __name__=='__main__':
    ans=run();print(ans);(HERE/'class-sizes.json').write_text(json.dumps(ans,indent=2)+'\n')
