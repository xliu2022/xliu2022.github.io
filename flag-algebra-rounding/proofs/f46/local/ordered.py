"""Compare all centered Taylor bounds against direct ordered tensor sums."""
import os,sys,json
from pathlib import Path
from math import comb,isqrt
from fractions import Fraction as Q
from collections import Counter
import numpy as np
def row(A,k,d):
    assert A.size==28**k and A.dtype=='i2'
    M=A.astype('i8').reshape((28,)*k)
    lengths=[]
    for j in range(k,-1,-1):
        assert int(abs(M).max())**2*M.size<1<<63
        lengths.append(Q(int((M*M).sum()),d*d))
        if j:M=M.sum(axis=-1,dtype='i8')
    lengths.reverse()
    result=[Q(int(M),d*28**k)]
    for h in range(1,k+1):
        sq=Q(comb(k,h),28**(k-h))**2*sum(Q(-1,28)**(h-j)*comb(h,j)*lengths[j]for j in range(h+1))
        assert sq>=0
        y=isqrt(int(sq*10**16))
        r=Q(y+1,10**8)if sq else Q(0)
        assert r*r>=sq
        result.append(r)
    return tuple(result)
def verify(path):
    expected=json.loads((Path(os.environ['D'])/'mass/centered.json').read_text())
    left={n:Counter(tuple(map(Q,t))for t in group)for n,group in expected.items()}
    def use(key,t):
        assert left[key][t]>0,(key,t)
        left[key][t]-=1
    with open(path,'rb')as f:
        for i in range(50):use('pair',row(np.fromfile(f,'i2',28**4),4,144))
        for i in range(13):
            for h in [0,1,1,1,2,2]:
                use('tri'+str(h),row(np.fromfile(f,'i2',28**3),3,3))
        assert f.read(1)==b''
    assert not any(sum(group.values())for group in left.values())
    print("All 50 pair and 78 triple Taylor envelopes agree by ordered enumeration.")
if __name__=='__main__':verify(sys.argv[1])
