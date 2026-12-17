"""Independent, exact verifier for 1342.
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
def test(path,lower,upper=None):
    f=np.load(path,allow_pickle=False)
    T=1<<int(f['power'])
    assert all(f['q%d'%k].dtype==np.int64 for k in range(127))
    assert f['lin'].dtype==np.int64 and f['lin'].shape==(192,)
    # All root multipliers may be signed in this formulation.
    W=f['lin'][:96].astype(object)-f['lin'][96:].astype(object)
    P=np.asarray(list(permutations(range(7))))
    def sub(n):return {t:rank(P[:,t]) for t in combinations(range(7),n)}
    B=sub(4)
    goal=int(rank(np.array([1,3,4,2])))
    assert goal==3
    common=420*T*T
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
            L=f['q%d'%num].astype(object)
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
    if lower is None: return const,slope,common,P,B
    if upper is not None:
        left=Fraction(lower)
        right=Fraction(upper)
        assert left<right
        for t in (left,right):
            num=slope*t.numerator-const*t.denominator
            assert all(n>0 for n in num)
            print('endpoint',t,'minimum integer margin',min(num))
        cut,h=max((Fraction(a,b),i)for i,(a,b)in enumerate(zip(const,slope))if b>0)
        veto=min([Fraction(a,b)for a,b in zip(const,slope)if b<0]+[Fraction(1)])
        print('lower crossing',cut,float(cut),'at',''.join(str(a+1) for a in P[h]))
        print('upper crossing',veto,float(veto),'negative slopes',int(sum(slope<0)))
        print('PASS interval excluded',lower,upper)
        return cut
    assert np.all(slope>0)
    L=Fraction(lower)
    diff=slope*L.numerator-const*L.denominator
    assert min(diff)>0
    p,h=max((Fraction(int(a),int(b)),i) for i,(a,b) in enumerate(zip(const,slope)))
    print('PASS all slopes positive and all 5040 host ratios below',lower)
    print('min slope numerator',min(slope),'denominator',common,'min integer slack',min(diff))
    print('maximum ratio',p,'=',float(p),'at',''.join(str(a+1) for a in P[h]))
    return p
if __name__=='__main__':test(*sys.argv[1:])
