"""Second independent verifier. Enumerate labelled extensions first, on both sides.
Ranks by lexicographic dictionary, sparse lookup without Gram or group reuse across roots.
"""
from itertools import permutations,combinations
from fractions import Fraction as Q
import numpy as np,sys
import independent
from math import factorial

def lex(v):
    return tuple(sorted(range(len(v)),key=lambda i:v[i]))
def compress(v):
    rank=lex(v)
    return tuple(rank.index(i) for i in range(len(v)))
def hosts(m):
    return list(permutations(range(m)))
def arrays(H,m):
    # Encode a subsequence of the host through its sorted position list.
    perm=hosts(m)
    lookup={lex(p):r for r,p in enumerate(perm)}
    index={sum(v<<(3*i) for i,v in enumerate(p)):j for p,j in lookup.items()}
    Z=np.full(8**m,-1,dtype=np.int32)
    Z[list(index)]=list(index.values())
    def pattern(mask):
        arr=np.argsort(H[:,mask],axis=1)
        return Z[arr@(8**np.arange(m))]
    return {mask:pattern(mask)for mask in combinations(range(8),m)}
def flags(k,f):
    m=4+k//2
    P=np.array(hosts(m))
    types={p:j for j,p in enumerate(hosts(k))}
    n=factorial(m)**2//(factorial(k)**2*factorial(m-k))
    which=np.zeros((len(types),n),int)
    matrix=np.zeros(1,dtype=object)
    boxes=[matrix]; starts=np.zeros(len(types),int);sizes=starts.copy()
    offset=1
    for b in range(len(types)):
        name=str(k)+'_'+str(b)
        if 'A'+name in f:
            pick=f['I'+name].tolist()
            v=f['A'+name].tolist()
            assert len(v)==len(set(pick))==len(pick) and max(pick)<n and min(pick)>=0
            z=np.array([[sum(a*b for a,b in zip(r,s)) for r in v] for s in v],dtype=object)
            starts[b]=offset
            sizes[b]=len(pick)
            which[b,pick]=np.arange(1,len(pick)+1)
            boxes.append(z.ravel())
            offset+=z.size
    counts=[0]*len(types);pos={}
    for slot in combinations(range(m),k):
        ix=[]
        for p in P:
            b=types[compress(tuple(p[i] for i in slot))]
            ix.append((b,which[b,counts[b]]))
            counts[b]+=1
        pos[slot]=np.array(ix,dtype=np.int32).T
    assert min(counts)==max(counts)==n
    return np.concatenate(boxes),starts,sizes,pos

def check(f7,f8,q,claim):
    if not __debug__: raise RuntimeError('no -O')
    assert q>=0
    H=np.array(hosts(8))
    rot={v:i for i,v in enumerate(hosts(8))}
    turn=np.array([rot[tuple(row.index(7-i)for i in range(8))]for row in hosts(8)])
    T=2**38
    X,Y=independent.test(f7)
    A,B=independent.test(f8,False)
    a=np.load(f8,allow_pickle=False)
    assert all(a[k].dtype==np.int64 for k in a.files)
    def lift(v):
        return sum(v[arr] for arr in sub[7].values())
    sub={m:arrays(H,m) for m in range(4,8)}
    x,y=lift(X),lift(Y)
    u,v=lift(A),lift(B)
    c,d=np.zeros((2,len(H)),dtype=object)
    W=a['eight'].astype(object).reshape(5,120)
    for tri in combinations(range(8),3):
        seq=tuple(i for i in range(8)if i not in tri)
        for root in seq:
            j=seq.index(root)
            mult=W[j,sub[5][seq]]
            d+=mult
            c+=mult*(sub[4][tuple(sorted(tri+(root,)))]==hosts(4).index((1,3,0,2)))
    d*=T*12;c*=T*12
    for k in (0,2,4,6):
        m=4+k//2
        dot,base,size,slots=flags(k,a)
        count=0;z=np.zeros(len(H),dtype=object)
        for first in combinations(range(8),m):
            for r in combinations(first,k):
                second=tuple(j for j in range(8) if j in r or j not in first)
                def read(t):
                    s=tuple(t.index(j) for j in r)
                    label=slots[s]
                    return label[:,sub[m][t]]
                typ,i=read(first)
                tt,j=read(second)
                assert np.array_equal(typ,tt)
                take=np.nonzero(i*j)[0]
                t=typ[take]
                z[take]+=dot[base[t]+size[t]*(j[take]-1)+i[take]-1]
                count+=1
        assert 3360%count==0
        c+=z*(3360//count)
        print('independent check',k,count,flush=True)
    for _ in range(4):
        u+=c;v+=d
        c=c[turn];d=d[turn]
    h=q.denominator*x+q.numerator*u
    r=q.denominator*y+q.numerator*v
    print('min slope',min(r))
    assert min(r)>0
    t=max(Q(i,j) for i,j in zip(h,r))
    print('exact ratio',t,float(t))
    assert t==claim

if __name__=='__main__': check(sys.argv[1],sys.argv[2],Q(sys.argv[3]),Q(sys.argv[4]))
