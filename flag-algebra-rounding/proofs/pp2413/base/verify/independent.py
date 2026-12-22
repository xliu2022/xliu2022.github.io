"""Independent, exact verifier for 2413.
Unlike check_flags.py it uses both orientations of every partition.
No solver or precomputed probability tables. Python+NumPy.
"""
from itertools import permutations,combinations
import math,numpy as np,sys
from fractions import Fraction
def rank(p):
    n=p.shape[-1]
    z=np.zeros(p.shape[:-1],dtype=np.int64)
    for a in range(n):
        z=z*(n-a)+(p[...,a,None]>p[...,a+1:]).sum(-1)
    return z
def test(path,primary=True):
    if not __debug__: raise RuntimeError('do not use -O')
    f=np.load(path,allow_pickle=False)
    T=2**38
    assert all(f[k].dtype==np.int64 for k in f.files)
    assert f['weight'].shape==(96,)
    W=f['weight'].astype(object)
    common=420*T*int(f['base'])
    P=np.asarray(list(permutations(range(7))))
    def sub(n):return {t:rank(P[:,t]) for t in combinations(range(7),n)}
    B=sub(4)
    goal=int(rank(np.array([2,4,1,3])))
    assert goal==10
    const=sum((v==goal).astype(int) for v in B.values()).astype(object)*(common//35)
    slope=np.zeros(len(P),dtype=object)+common
    num=0
    for k,size in zip((1,3,5),(96,200,36)):
        m=(7+k)//2
        mp=np.array(list(permutations(range(m))))
        host=sub(m)
        lookup={};F=math.factorial(k)
        for i,mask in enumerate(combinations(range(m),k)):
            rep=rank(mp[:,mask])
            lookup[mask]=idx=np.zeros(len(mp),np.int64)
            for j in range(F):
                ix=np.flatnonzero(rep==j)
                idx[ix]=np.arange(len(ix))+i*len(ix)
        matrices=[]
        for j in range(F):
            L=f['G%d'%num].astype(object) if 'G%d'%num in f else np.zeros((size,0),dtype=object)
            assert L.shape[0]==size
            matrices.append(L@L.T)
            num+=1
        G=np.stack(matrices)
        blockcount=0
        coef=420//(math.comb(7,k)*math.comb(7-k,m-k))
        contribution=np.zeros(len(P),dtype=object)
        for r in combinations(range(7),k):
            b=rank(P[:,r])
            other=sorted(set(range(7))-set(r))
            def label(a):
                seq=tuple(sorted(a))
                v=host[seq]
                return lookup[tuple(seq.index(i)for i in r)][v],v
            for chosen in combinations(other,m-k):
                i,_=label(r+chosen)
                j,v=label(set(range(7))-set(chosen))
                contribution+=G[b,i,j]
                blockcount+=1
                if k==1:
                    w=W[i]*3*T
                    const+=w*(v==goal).astype(int)
                    slope+=w
        assert blockcount*coef==420
        const+=contribution*coef
    assert num==127
    assert rank(P).tolist()==list(range(5040))
    # Use clockwise quarter turns.
    rr=rank(6-np.argsort(P,axis=1))
    allconst,allslope=const.copy(),slope.copy()
    for i in range(3):
        const=const[rr]
        slope=slope[rr]
        allconst+=const
        allslope+=slope
    assert min(allslope)>0
    result=max(Fraction(c,d) for c,d in zip(allconst,allslope))
    print('PASS all ordered splits, min D',min(allslope),'max ratio',result)
    if primary:assert result==Fraction(294663031210307331897681,2812495448728776841625600)
    return allconst,allslope
if __name__=='__main__':test(sys.argv[1])
