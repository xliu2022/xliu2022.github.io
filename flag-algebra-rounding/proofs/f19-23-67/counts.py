"""Induced small-graph distributions in the seven templates. Graph6 uses the upper triangle by columns."""
if not __debug__:
    raise RuntimeError("Run the verifier without Python's -O or -OO option.")

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path
import numpy as np

def bit(i,j):
    return 1 << (comb(max(i,j),2)+min(i,j))


def template(case):
    deterministic = {
        19:(5,"01 12 23 34 04","",""),
        22:(4,"01 02 13","","01"),
        34:(6,"01 02 03 04 14 23 24 25 45","","024"),
        62:(6,"01 05 12 14 15 23 24 25 35","034","125"),
        67:(4,"01 23","01",""),
        23:(4,"","",""),
        39:(8,"","01234567","")}
    m,edges,cliques,recursive=deterministic[case]
    adj=np.zeros((m,m),dtype=int)
    for i,j in edges.split():
        adj[int(i),int(j)]=adj[int(j),int(i)]=1
    for i in cliques: adj[int(i),int(i)]=1
    for i in recursive: adj[int(i),int(i)]=-1
    if case==67:
        for i,j in [(0,3),(1,2)]: adj[i,j]=adj[j,i]=2
    if case==23:
        adj[0,1]=adj[1,0]=2
        adj[2,3]=adj[3,2]=3
    if case==39:
        for i,j in combinations(range(8),2):
            adj[i,j]=adj[j,i]=int(i//4==j//4 and i//2!=j//2)
    return adj


class Catalogue:
    def __init__(self, directory):
        self.directory=Path(directory)
        self.lookup={}
        self.masks={}
        for n in range(1,9):
            self.lookup[n]=np.memmap(self.directory/f'map{n}.bin',dtype='u2',mode='r')
            names=(self.directory/f'h{n}.g6').read_bytes().splitlines()
            self.masks[n]=[sum((((g[1+k//6]-63)>>(5-k%6))&1)<<k for k in range(comb(n,2))) for g in names]
            assert len(set(self.masks[n]))==len(names)
            assert all(self.lookup[n][mask]==i for i,mask in enumerate(self.masks[n]))


def compositions(n,m):
    for bars in combinations(range(n+m-1),m-1):
        ends=(-1,*bars,n+m-1)
        yield tuple(y-x-1 for x,y in zip(ends,ends[1:]))


@lru_cache(None)
def lift(mask, n, start):
    return sum(bit(i+start,j+start) for j in range(n) for i in range(j) if mask & bit(i,j))


def free_patterns(bits):
    masks=np.zeros(1,dtype='i8')
    counts=np.zeros(1,dtype='i8')
    for b in bits:
        masks=np.r_[masks,masks+b]; counts=np.r_[counts,counts+1]
    return masks,counts


def occupancy_terms(case, n, catalogue, support):
    """Each row is a host, occupancy, free-edge successes/failures, recursive subhosts, and multiplicity."""
    adj=template(case); m=len(adj)
    for sizes in compositions(n,m):
        sides=[a for a,v in enumerate(sizes) for _ in range(v)]
        rows=[(i,j,adj[sides[i],sides[j]]) for j in range(n) for i in range(j)]
        base=sum(bit(i,j) for i,j,kind in rows if kind==1)
        ways=factorial(n)//prod(factorial(s) for s in sizes)
        a_bits=[bit(i,j) for i,j,k in rows if k==2]
        b_bits=[bit(i,j) for i,j,k in rows if k==3]
        recursive=[(v,sum(sizes[:i])) for i,v in enumerate(sizes) if v>=2 and adj[i,i]==-1]
        if recursive and recursive[0][0]==n:
            continue
        if recursive:
            assert not a_bits and not b_bits
            for inner in product(*(support[v] for v,_ in recursive)):
                mask=base
                for (v,start),h in zip(recursive,inner):
                    mask |= lift(catalogue.masks[v][h],v,start)
                sub=tuple(sorted((v,h) for (v,_),h in zip(recursive,inner)))
                yield int(catalogue.lookup[n][mask]),sizes,(0,0,0,0),sub,ways
        elif a_bits or b_bits:
            a,i=free_patterns(a_bits); b,j=free_patterns(b_bits)
            masks=(base+a[:,None]+b).ravel()
            hosts=catalogue.lookup[n][masks].astype('i8')
            stride=(len(a_bits)+1)*(len(b_bits)+1)
            codes=hosts*stride+(i[:,None]*(len(b_bits)+1)+j).ravel()
            codes,counts=np.unique(codes,return_counts=True)
            for code,count in zip(codes.tolist(),counts.tolist()):
                h,e=divmod(code,stride); ea,eb=divmod(e,len(b_bits)+1)
                yield h,sizes,(ea,len(a_bits)-ea,eb,len(b_bits)-eb),(),ways*count
        else:
            yield int(catalogue.lookup[n][base]),sizes,(0,0,0,0),(),ways


def signature(case,sizes):
    # Factors shared by symmetric parts are recorded once.
    if case==19: return sizes
    if case in (67,23): return (sum(sizes[:2]),sum(sizes[2:]))
    if case==39: return (sum(sizes[:4]),sum(sizes[4:]),sum(sizes[:2]),sum(sizes[2:4]),sum(sizes[4:6]),sum(sizes[6:]))
    rec={22:(0,1),34:(0,2,4),62:(1,2,5)}[case]
    k=sum(sizes[i] for i in rec)
    return (k,sum(sizes)-k)


def catalogue_terms(case, catalogue, order=8):
    support={1:[0]}; total={}
    for n in range(2,order+1):
        by=defaultdict(Counter)
        for h,ss,ex,sub,c in occupancy_terms(case,n,catalogue,support):
            by[(signature(case,ss),ex,sub)][h]+=c
        total[n]=dict(by); support[n]=sorted({h for d in by.values() for h in d})
    return total,support
