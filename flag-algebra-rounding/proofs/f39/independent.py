"""A direct degree test reconstructs every rooted control and the four-cycle seed rows."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod, perm, lcm
from pathlib import Path
import argparse,json
import numpy as np
from rooted import coefficients,rooted_exteriors
from detectors import actual_repairs, gallery, graphs

def position(i,j):
    a,b=sorted((i,j))
    return b*(b-1)//2+a

def direct_controls():
    C,den,occ,grid,_,_,_,_=coefficients()
    orbits,_,_,_,_=rooted_exteriors()
    # Keep the same row names; no exterior orbit size or transfer matrix is used here.
    reps=np.array([g for g,_ in orbits[5]],dtype='i8')
    kgrid=np.asarray(grid)
    seen={}
    scale=6**5
    for k in range(6):
        n=5-k
        for cols in combinations_with_replacement(range(4),n):
            count=tuple(cols.count(i) for i in range(4))
            coeff=np.zeros((256,len(reps)),dtype='i8')
            for rooted_ones in product(*(range(h+1) for h in count)):
                marked=[int(cols[:v].count(c)<rooted_ones[c]) for v,c in enumerate(cols)]
                coredeg=np.array([sum(c==b or c//2!=b//2 for j,b in enumerate(cols) if j!=v)+marked[v]
                                  for v,c in enumerate(cols)])
                source=np.zeros(len(reps),dtype='i8')
                for subset in combinations(range(1,6),k):
                    seen_root=np.array([(reps>>position(0,i))&1 for i in subset],dtype='i8').reshape(k,len(reps))
                    ds=np.zeros((6,len(reps)),dtype='i8')
                    ds[0]=sum(marked)+seen_root.sum(axis=0)
                    if n:ds[1:n+1]=coredeg[:,None]
                    for z,i in enumerate(subset):
                        ds[1+n+z]=seen_root[z]+sum((reps>>position(i,j))&1 for j in subset if i!=j)
                    source+=((ds==0).sum(axis=0)==1)&((ds==4).sum(axis=0)==1)&((ds==2).sum(axis=0)==4)
                if not source.any():continue
                assert max(count)<=2
                mult=factorial(n)//prod(factorial(h) for h in count)
                mult*=prod(comb(h,y) for h,y in zip(count,rooted_ones))
                weights=np.full(256,mult*scale,dtype='i8')
                for i,(h,y) in enumerate(zip(count,rooted_ones)):
                    if not h:continue
                    z=kgrid[:,i]
                    factors=np.array([perm(int(u),y)*perm(3-int(u),h-y) for u in z],dtype='i8')
                    assert (weights*factors%perm(3,h)==0).all()
                    weights=weights*factors//perm(3,h)
                coeff+=weights[:,None]*source
            if coeff.any():
                key=count+(k,)
                seen[key]=True
                ix=occ.index(key)
                assert np.array_equal(coeff*den,C[:,:,ix]*scale)
    assert set(seen)==set(occ)
    return len(reps)*len(grid)*len(occ)

def direct_seed():
    hosts=np.array(graphs(8),dtype='i8')
    h=gallery(8)
    true=actual_repairs(hosts)
    deg=np.zeros((8,8,len(hosts)),dtype='i8')
    for i,j in combinations(range(8),2):
        deg[i,j]=deg[j,i]=(hosts>>position(i,j))&1
    cycles=np.zeros(len(hosts),dtype='i8')
    none=np.zeros_like(cycles);bad=np.zeros_like(cycles)
    for A in combinations(range(8),4):
        # Disjoint diagonals and all four cycle edges, counted once per induced square.
        rest=sorted(set(range(8))-set(A))
        for other in A[1:]:
            i,j=A[0],other
            k,l=sorted(set(A)-{i,j})
            C=(1-deg[i,j])*(1-deg[k,l])*deg[i,k]*deg[i,l]*deg[j,k]*deg[j,l]
            cycles+=C
            # Label by the root(s) to which the vertex is NONadjacent.
            touches=np.array([1-deg[v,A,:] for v in rest])
            active=touches.sum(axis=1)==1
            none+=C*(~active).all(axis=0)
            L=touches.argmax(axis=1)
            diag={tuple(sorted((A.index(i),A.index(j)))),tuple(sorted((A.index(k),A.index(l))))}
            for u,v in combinations(range(4),2):
                opposite=np.zeros(len(hosts),dtype=bool)
                for b,c in diag:opposite|=((L[u]==b)&(L[v]==c))|((L[u]==c)&(L[v]==b))
                sameblock=active[u]&active[v]
                bothoutside=(~active[u])&(~active[v])
                should=sameblock&~opposite
                bad+=C*(~bothoutside)*(should!=deg[rest[u],rest[v]])
    assert np.array_equal(cycles,h[:,0]) and np.array_equal(none,h[:,10]) and np.array_equal(bad,true)
    return len(hosts)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--save',type=Path);a=ap.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    r=dict(seed_hosts=direct_seed(),rooted_coefficients=direct_controls())
    print(json.dumps(r,indent=2))
    if a.save:a.save.write_text(json.dumps(r,indent=2)+'\n')
