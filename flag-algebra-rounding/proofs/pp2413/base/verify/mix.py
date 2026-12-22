"""Combine two complete affine certificates and compare every host exactly."""
from u8 import verify8,rank,np,permutations,combinations,F
from independent import test
import sys
def verify_mix(path1,path2,weight,cutoff):
    if not __debug__:raise RuntimeError('no -O')
    q=F(weight)
    assert q>0
    X,Y=test(path1)
    C,D,_=verify8(path2)
    P=np.array(list(permutations(range(8))))
    idx=[rank(P[:,t]) for t in combinations(range(8),7)]
    A=q.denominator*sum(X[i]for i in idx)+q.numerator*C
    B=q.denominator*sum(Y[i]for i in idx)+q.numerator*D
    assert min(B)>0
    val=max(F(a,b) for a,b in zip(A,B))
    print('ratio',val,'~',float(val),'min slope',min(B))
    assert val<F(cutoff)
    print('PASS all hosts <',cutoff)
if __name__=='__main__':verify_mix(*sys.argv[1:])
