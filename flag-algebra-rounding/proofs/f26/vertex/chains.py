"""Cubic polarizations of the simultaneous charge on nested binary root rows."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil
from pathlib import Path
import argparse,hashlib
import numpy as np
from caps import HERE,upper_sqrt
from root_enumeration import LABELS

SLOTS=list(permutations(range(3)))
SIZE=4**10
PLACE=[4**(9-i) for i in range(10)]


def increments(cols,mask):
    updates=defaultdict(int)
    for perm in SLOTS:
        ranges={i:[0,3] for i in cols}
        for j,(i,p) in enumerate(zip(cols,perm)):
            if mask>>j&1:ranges[i][0]=max(ranges[i][0],p+1)
            else:ranges[i][1]=min(ranges[i][1],p)
        if any(lo>hi for lo,hi in ranges.values()):continue
        variants=[]
        for i,(lo,hi) in ranges.items():
            if lo==0:variants.append([(0,1)]+[(j*PLACE[i],-1) for j in range(hi+1,4)])
            else:variants.append([(j*PLACE[i],1) for j in range(lo,hi+1)])
        for choice in product(*variants):
            at=sum(x for x,n in choice);sgn=1
            for x,n in choice:sgn*=n
            updates[at]+=sgn
    return [(i,w) for i,w in updates.items() if w]


def weights(ppm):
    s=F(ppm,10**6);out=[]
    for h,ss in ((1,3),(2,5),(3,9)):
        z=upper_sqrt(s*100*h/3)
        out.append(10**6+ceil(10**6*(10*upper_sqrt(s*(ss-F(9,10)))+3*z*z+z**3)))
    return out


def build(bands,directory):
    groups=defaultdict(list)
    costs={m:np.zeros((SIZE,2),dtype=np.int32) for m in bands}
    weight={m:weights(m) for m in bands}
    cache={}
    for line in (HERE/'charges.tsv').read_text().splitlines():
        a,b,c,d,f,h,_,_,u,j=map(int,line.split())
        groups[a,b,h%4].append(((c,d,f),h//4,(u,j)))
    for rows in groups.values():
        A=np.zeros((SIZE,3,2),dtype=np.int32)
        for col,head,w in rows:
            key=(col,head)
            if key not in cache:cache[key]=increments(col,head)
            cat=max(col.count(i) for i in col)-1
            for idx,mul in cache[key]:
                A[idx,cat,0]+=mul*w[0];A[idx,cat,1]+=mul*w[1]
        # Mobius inversion adds the constant in each coordinate just once.
        table=A.reshape((4,)*10+(3,2))
        for site in range(10):
            v=table.swapaxes(0,site)
            v[1:]+=v[:1]
        assert A.min()>=0 and A.max()<=720000
        for m in bands:
            v=sum(A[:,h,:].astype(np.int64)*w for h,w in enumerate(weight[m]))
            np.maximum(costs[m],(v+359999)//360000,out=costs[m],casting='unsafe')
    sym=[]
    for p in permutations(range(5)):
        sym.append([LABELS.index(tuple(sorted((p[i],p[j])))) for i,j in LABELS])
    directory.mkdir(parents=True,exist_ok=True)
    for m,al in costs.items():
        for ch in range(2):
            core=al[:,ch].copy().reshape((4,)*10);dst=al[:,ch].reshape((4,)*10)
            for g in sym:
                if ch and g[0]!=0:continue
                np.maximum(dst,core.transpose(g),out=dst)
        file=directory/f'charge{m}.bin';al.astype('<i4',copy=False).tofile(file)
        print(m,hashlib.sha256(file.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('bands',type=int,nargs='+')
    a=parser.parse_args()
    build(a.bands,a.directory)
