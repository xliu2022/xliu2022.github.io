"""Direct subset checks for pair flips and singletons in both orders. Uses uncompressed adjacency arrays."""
from counts import *
from itertools import combinations, permutations
def graphs(names,k):
    return np.array([sum(1<<i for i in range(k*(k-1)//2)if (ord(s[1+i//6])-63)&(32>>i%6))for s in names],dtype='i8')
def path_set():
    flags=np.zeros(32768,dtype='i8')
    for g in range(32768):
        if g.bit_count()!=5:continue
        nbs=[[j for j in range(6) if i!=j and g&bit(i,j)]for i in range(6)]
        if sorted(map(len,nbs))!=[1,1,2,2,2,2]:continue
        seen={0}
        for it in range(5):seen.update(v for u in tuple(seen) for v in nbs[u])
        if len(seen)==6:flags[g]=1
    assert sum(flags)==360
    return flags
def audit8(names,opt):
    H=graphs(names,8);f=path_set()
    lookup=[]
    for g in range(64):
        patterns=[sub(g,[i,1-i,j,5-j])for i in [0,1]for j in [2,3]]
        lookup.append(min(patterns))
    lt=np.array([sorted(set(lookup)).index(p)for p in lookup])
    u=np.zeros_like(opt);r=np.arange(len(H))
    for x,y in combinations(range(8),2):
        t=[i for i in range(8) if i not in (x,y)]
        G=sub(H,t)
        for v in t:
            ind=2*((H&bit(v,x)!=0).astype(int)+(H&bit(v,y)!=0))+(H&bit(x,y)!=0)
            u[r,ind]+=f[G];u[r,ind+6]+=1
        for a,b in combinations(range(6),2):
            d=f[G]-f[G^bit(a,b)]
            live=np.flatnonzero(d)
            four=sub(H[live],[t[a],t[b],x,y])
            u[live,12+lt[four]]+=d[live]
    assert np.array_equal(u,opt)
    print('PASS direct 8-point pair and singleton audit.',flush=True)
