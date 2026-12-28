"""Check the cone bounds by the smallest-support criterion instead of subdivisions.

A negative minimum on the simplex has a minimizer on a smallest face S.
In that face all coordinates are positive, the Hessian on the tangent space
is positive definite, and A_S x = value * 1. In particular A_S is nonsingular
and A_S z = -1 has a positive solution. All testing uses Python integers.
"""
import os,sys
from pathlib import Path
from itertools import combinations
from collections import Counter
from multiprocessing import get_context
import numpy as np
if not __debug__:raise RuntimeError("Use assertions")
def positive_solution(m,ids):
    # Last column is the fixed RHS -1. Row multiplications keep the same
    # affine system. Return false on a singular principal submatrix.
    a=[[m[i][j] for j in ids]+[-1]for i in ids]
    n=len(a)
    for j in range(n):
        if not a[j][j]:
            for i in range(j+1,n):
                if a[i][j]:
                    a[j],a[i]=a[i],a[j];break
            else:return False
        p=a[j][j]
        if j==n-1 and a[j][n]*p<=0:return False
        for i in range(j+1,n):
            c=a[i][j]
            if not c:continue
            for k in range(j+1,n+1):a[i][k]=p*a[i][k]-c*a[j][k]
            a[i][j]=0
    # Solve in integer numerators with a common positive denominator.
    x=[0]*n;den=1
    for i in reversed(range(n)):
        val=den*a[i][n]-sum(x[j]*a[i][j]for j in range(i+1,n))
        if val*a[i][i]<=0:return False
        mul=abs(a[i][i])
        for j in range(i+1,n):x[j]*=mul
        x[i]=abs(val);den*=mul
    assert all(t>0 for t in x)
    assert all(sum(m[i][j]*v for j,v in zip(ids,x))==-den for i in ids)
    return True

def examine(n):
    m=allm[n].tolist()
    assert all(m[i][i]>=0 for i in range(9))
    mask=[sum(1<<i for i,q in enumerate(row)if q<0)for row in m]
    used=[i for i in range(9)if mask[i]]
    c=Counter()
    # A support of size 1 was checked above. Each row must have a negative
    # entry. On a minimal face, e_i-e_j must give strictly positive curvature.
    for k in range(2,len(used)+1):
        for ids in combinations(used,k):
            h=sum(1<<i for i in ids)
            if any((mask[j]&h)==0 for j in ids):continue
            if any(2*m[i][j]>=m[i][i]+m[j][j]for i,j in combinations(ids,2)):continue
            assert not positive_solution(m,ids),(n,ids)
            c[k]+=1
    return c
def run(path):
    global allm
    allm=np.fromfile(path/'test_matrices',dtype=np.int64).reshape(28*13*73,9,9)
    assert np.array_equal(allm,allm.swapaxes(1,2))
    with get_context('fork').Pool(int(os.getenv('P6_WORKERS','6')))as p:
        rs=p.map(examine,range(len(allm)),chunksize=24)
    total=Counter()
    for result in rs:total.update(result)
    print('PASS all',len(allm),'simplex tests by stationary faces,',sum(total.values()),
          'candidate supports checked by exact elimination, counts',sorted(total.items()))
if __name__=='__main__':run(Path(sys.argv[1]))
