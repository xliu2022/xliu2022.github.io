"""All disjoint products of a three- and a five-vertex event as integer counts out of 56."""
from counts import *
def product():
    ids=np.full(1024,-1,dtype=int)
    reps=[]
    for g in range(1024):
        if ids[g]>=0:continue
        for p in permutations(range(5)):
            ids[sub(g,p)]=len(reps)
        reps.append(g)
    assert len(reps)==34
    H=np.array([read(v) for v in (ROOT/'data/hosts.g6').read_bytes().splitlines()])
    C=np.zeros((len(H),4,34),dtype='i8')
    pop=np.array([j.bit_count()for j in range(8)])
    for S in combinations(range(8),3):
        T=sorted(set(range(8))-set(S))
        C[np.arange(len(H)),pop[sub(H,S)],ids[sub(H,T)]]+=1
    assert (C.sum(axis=(1,2))==56).all()
    assert reps[0]==0 and reps[27]==sum(bit(i,j)for i,j in [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4)])
    return C

def audit_joint(C):
    # Independent degree/triangle invariant and a separate row-major adjacency encoding.
    hosts=(ROOT/'data/hosts.g6').read_bytes().splitlines()
    n=len(hosts)
    A=np.zeros((8,8,n),np.int64)
    for j in range(1,8):
        for i in range(j):
            k=j*(j-1)//2+i
            A[i,j]=A[j,i]=[((line[1+k//6]-63)>>(5-k%6))&1 for line in hosts]
    pairs=list(combinations(range(5),2))
    # Classify by the degree sequence and the number of triangles, then
    # check the induced partition of all 1024 graphs is exactly the orbit partition.
    ids={};lookup=np.zeros(1024,int);keys=[]
    for g in range(1024):
        nbr=[set()for _ in range(5)]
        for k,(i,j)in enumerate(pairs):
            if g>>k&1:nbr[i].add(j);nbr[j].add(i)
        key=(tuple(sorted(map(len,nbr))),sum(len(nbr[i]&nbr[j]) for i,j in pairs if j in nbr[i]))
        h=sum(bit(i,j) for i,j in pairs if i in nbr[j])
        keys.append(key)
        ids[key]=min(h,ids.get(key,h))
    assert len(ids)==34
    codes=sorted(ids.values())
    for g in range(1024):
        h=sum(bit(i,j)for k,(i,j) in enumerate(pairs)if g>>k&1)
        assert min(sub(h,p)for p in permutations(range(5)))==ids[keys[g]]
        lookup[g]=codes.index(ids[keys[g]])
    other=np.zeros_like(C)
    for cl in combinations(range(8),5):
        x,y,z=sorted(set(range(8))-set(cl))
        e=A[x,y]+A[x,z]+A[y,z]
        g=sum(A[cl[i],cl[j]]<<k for k,(i,j)in enumerate(pairs))
        other[np.arange(n),e,lookup[g]]+=1
    assert np.array_equal(C,other)
    print('Independent 3+5 census agrees on all 12346 hosts.',flush=True)
