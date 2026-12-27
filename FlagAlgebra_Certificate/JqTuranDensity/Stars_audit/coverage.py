"""Independent coverage check of the J4 frame inequality in Section 3.
Requires NumPy. No import from the original verification code.
All 105 labelled stars are generated before splitting off vertex 6.
For each allowed six-vertex representative, form the new six-vertex
restrictions by direct relabelling, and check the tie multiplicity formula.
"""
import numpy as np
from math import comb
from itertools import combinations, permutations
from collections import Counter

def check(ok):
    if not ok: raise ValueError('Coverage error')

def coord(triple):
    return sum(comb(v,k+1) for k,v in enumerate(sorted(triple)))

def star(center,leaves):
    return sum(1<<coord((center,i,j)) for i,j in combinations(leaves,2))

verts=set(range(7))
stars={star(x,S) for x in verts for S in combinations(verts-{x},4)}
check(len(stars)==105)
low=(1<<20)-1
roots=[s for s in stars if s<=low]
links=[s>>20 for s in stars if not s&low]
mixed=[(s&low,s>>20) for s in stars if s>low and s&low]
check((len(roots),len(links),len(mixed))==(30,15,60))

def avoid(width, forbidden):
    masks=np.arange(1<<width,dtype=np.int32)
    for f in forbidden:
        masks=masks[(masks&f)!=f]
    return masks
allowed=avoid(20,roots)
new=avoid(15,links)
codes=np.full(1<<20,-2,dtype=np.int32)
codes[allowed]=-1
edges=list(combinations(range(6),3))
perm=np.array([[1<<coord([P[i] for i in e]) for P in permutations(range(6))] for e in edges],dtype=np.int32)
rep=[]
for m in allowed:
    if codes[m]!=-1: continue
    orb=np.unique(perm[[i for i,e in enumerate(edges) if int(m)&(1<<coord(e))]].sum(axis=0,dtype=np.int32))
    check(orb[0]==m and np.all(codes[orb]==-1))
    codes[orb]=len(rep)
    rep.append((int(m),len(orb)))
check(len(rep)==1513 and sum(t for m,t in rep)==len(allowed))
print('J4-free labelled six-vertex masks, six-orbits, possible new links:',len(allowed),len(rep),len(new),flush=True)
# The embedding of the k-th new deletion comes from ascending retained labels.
oldpart=np.zeros((6,len(rep)),dtype=np.int32)
linkpart=np.zeros((6,len(new)),dtype=np.int32)
patterns=np.array([r for r,t in rep],dtype=np.int32)
for k in range(6):
    order=sorted(verts-{k})
    for e in edges:
        src=coord([order[i] for i in e])
        dst=coord(e)
        if src<20: oldpart[k] |= ((patterns>>src)&1)<<dst
        else: linkpart[k] |= ((new>>(src-20))&1)<<dst

reject={s:((new&s)==s) for a,s in mixed}
weight=420 # divisible by 1 through 7
labelled=np.zeros(36,dtype=np.int64)
recovered=labelled.copy()
sizes=np.array([int(h).bit_count() for h in new],dtype=np.int32)
tied=Counter()
selected=[]
for i,(m,mult) in enumerate(rep):
    ok=np.ones(len(new),dtype=bool)
    for a,s in mixed:
        if m&a==a: ok &= ~reject[s]
    inds=np.flatnonzero(ok)
    n=sizes[inds]+m.bit_count()
    labelled+=mult*np.bincount(n,minlength=36)
    deletes=codes[linkpart[:,inds]+oldpart[:,i,None]]
    check(np.all(deletes>=0))
    keep=deletes.min(axis=0)>=i
    if __name__!='__main__':
        selected.append(m+(new[inds[keep]].astype(np.int64)<<20))
    ties=1+(deletes[:,keep]==i).sum(axis=0)
    for k,count in enumerate(np.bincount(ties,minlength=8)):
        if count:
            tied[k]+=int(count)
            recovered+=7*mult*(weight//k)*np.bincount(n[keep][ties==k],minlength=36)
check(np.all(recovered==weight*labelled))
check(labelled[28]==30 and labelled[29:].sum()==0 and sum(tied.values())==4761764)
print('Kept by number of minimum deletions:',dict(sorted(tied.items())))
print('Retained tests:',sum(tied.values()))
print('Labelled seven-vertex J4-free masks:',sum(labelled))
print('By edge count 0 through 28:',labelled[:29].tolist())
print('PASS. Direct counts agree at every edge count with the retained tests reweighted by 7 * orbit_size / ties.')
