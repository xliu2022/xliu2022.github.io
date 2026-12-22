from u7 import verify,pattern,choose,P,Q
from support import basis,supp
import sys
import independent
import numpy as np
from math import comb
def check(path,kind,cutoff=None):
    A,Z=verify(path)
    C,D=independent.test(path,False)
    assert all(A[p]==(int(C[i]),int(D[i])) for i,p in enumerate(A))
    val={}
    for p,(a,b) in A.items():
        endpoint=Q('.104739955') if b>=0 else Q('.104769')
        val[p]=(a-endpoint*b)/Z
    for k in kind.split('+'):
        n=int(k[0]);B=set(basis(n))
        if k=="5x":B={(1,4,2,0,3)}
        if k=="5y":B={(3,0,2,4,1)}
        for p in A:
            if k[1]!='a':
                t=sum(pattern(p,s) in B for s in choose(P,n))
            else:
                t=sum(pattern(p,s) not in supp(n)for s in choose(P,n))
            val[p]+=Q(t,comb(7,n))
    ub=max(val.values())
    print(kind,'worst',ub,float(ub))
    if cutoff is not None:
        assert ub<Q(cutoff)
        print('PASS penalty',kind,'<',cutoff)
if __name__=='__main__':check(*sys.argv[1:])
