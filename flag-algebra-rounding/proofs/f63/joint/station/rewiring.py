"""Raw numerators for three-anchor rewiring in F63. The common denominator is 336."""
from pathlib import Path
from itertools import combinations, permutations
import numpy as np
if not __debug__:raise RuntimeError('assertions required')
BASE=Path(__file__).resolve().parent
HOSTS=BASE.parents[1]/'six'/'flag'/'hosts.g6'
EQUAL=((0,142),(0,150),(0,232),(1,240),(2,204),(2,212),(2,232))
def target():
    g=np.arange(32768)
    a=np.zeros((6,6,len(g)),np.uint8)
    for i,j in combinations(range(6),2):
        a[i,j]=a[j,i]=g>>(i+j*(j-1)//2)&1
    d=a.sum(axis=1)
    v=np.all(np.sort(d,axis=0)==np.array([[1,2,2,2,3,4]]).T,axis=0)
    b=(d==1);j=(a*b[None,:,:]).sum(1)
    ok=(j*(d==2)).sum(0)==1
    h=(a*(d==4)[None,:,:]).sum(1)
    C=(v&ok&((j*h).sum(0)==1)).astype('i4')
    assert C.sum()==360
    return C
def raw(labels=EQUAL,hosts=HOSTS):
    names=Path(hosts).read_bytes().split()
    assert len(names)==12346 and all(len(w)==6 and w[0]==71 for w in names)
    bits=np.unpackbits(np.frombuffer(b''.join(names),dtype='u1').reshape(-1,6)[:,1:].copy()-63,axis=1).reshape(len(names),5,8)[:,:,2:].reshape(len(names),30)
    row=np.zeros((8,8,len(names)),np.int32)
    for i,j in combinations(range(8),2):row[i,j]=row[j,i]=bits[:,i+j*(j-1)//2]
    okay=target();result=np.zeros((len(names),len(labels)),np.int32)
    for i,j,k in permutations(range(8),3):
        tag=row[i,j]+2*row[i,k]+4*row[j,k]
        s=sorted(set(range(8))-{i,j,k})
        base=sum(row[a,b]<<(p+q*(q-1)//2)for p,a in enumerate(s) for q,b in enumerate(s) if p<q)
        # The first anchor itself, followed by alternatives computed independently.
        w=okay[base+sum(row[i,b]<<(10+q) for q,b in enumerate(s))]
        x=row[i,s]+2*row[j,s]+4*row[k,s]
        for c,(d,r) in enumerate(labels):
            z=okay[base+sum(((r>>x[q])&1)<<(10+q) for q in range(5))]
            result[:,c]+=(tag==((1<<d)-1))*(w-z)
    return result
