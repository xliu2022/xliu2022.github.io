"""Integer verification of the inequalities on the cube of one-vertex extensions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import *
from pathlib import Path
import json,gzip
R=Path(__file__).resolve().parent
pairs=[(i,j) for j in range(5) for i in range(j)]
def bit(i,j):return 1<<pairs.index(tuple(sorted((i,j))))
P5={sum(bit(v[i],v[i+1])for i in range(4))for v in permutations(range(5))}
assert len(P5)==60
def code(t):return sum(1<<l for l,(i,j)in enumerate(pairs) if j<len(t) and adjacent(t[i],t[j]))
def root():
    generators=json.loads(gzip.decompress((R.parent/'weights'/'weighted9.json.gz').read_bytes()))[2]
    for g in generators:
        assert sorted(g)==list(V) and all(adjacent(i,j)==adjacent(g[i],g[j]) for i,j in combinations(V,2))
    # All deterministic codes, quotiented only by genuine automorphisms.
    T={}
    for line in (R.parent/'rows'/'vertex.txt').read_text().splitlines():
        k,y=map(int,line.split());assert 0<=k<2**20 and k not in T and y>=0
        T[k]=y
    lab=[-1]*2**20
    act=[([sum(1<<g[i] for i in range(10) if a>>i&1) for a in range(1024)],
          [sum(1<<g[i+10] for i in range(10) if a>>i&1) for a in range(1024)]) for g in generators]
    for k in T:
        assert lab[k]<0
        st=[k];lab[k]=k
        while st:
            a=st.pop()
            for u,v in act:
                b=u[a&1023]+v[a>>10]
                if lab[b]<0:lab[b]=k;st.append(b)
                else:assert lab[b]==k
    assert min(lab)>=0
    legal={sum(1<<j for j in adj[i])+(h<<i) for i in V for h in [0,1]}
    assert len(legal)==40 and {b for b,k in enumerate(lab) if T[k]==0}==legal
    assert min(sum(adjacent(i,k)!=adjacent(j,k)for k in V if k!=i and k!=j)for i,j in combinations(V,2))>=8
    return T,lab,legal

def prepare():
    N=[sum(1<<j for j in adj[i]) for i in V]
    patterns=[]
    for v in combinations(V,4):
        m=code(v); mask=sum(1<<j for j in v)
        A=((1<<20)-1)^mask
        for i in v:A&=N[i]
        for b in range(16):
            if m+64*b in P5:patterns.append((v,mask,sum((b>>k&1)<<i for k,i in enumerate(v)),A))
    cones=[(v,sum(1<<i for i in v)) for v in combinations(V,5) if path(v)]
    reps=[]
    for i in V:
        row=[]
        for j,k in combinations([h for h in V if h!=i],2):
            m=code((i,i,j,k))+64
            for b in range(4):
                w=m+256*b
                if w in P5 or w+1 in P5:
                    row.append(((i,i,j,k),(1<<j)+(1<<k),((b&1)<<j)+((b>>1)<<k),N[i]&N[j]&N[k],2))
        for j in V:
            if j==i or adjacent(i,j):continue
            for v in [(i,i,i,j),(i,i,j,j)]:
                row.append((v,1<<j,1<<j,N[i]&N[j],1))
        reps.append(row)
    return N,patterns,cones,reps
