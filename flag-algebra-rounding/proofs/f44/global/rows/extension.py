import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import *
from pathlib import Path
import json
R=Path(__file__).resolve().parent
pairs=[(i,j) for j in range(5) for i in range(j)]
def bit(i,j):return 1<<pairs.index(tuple(sorted((i,j))))
P5={sum(bit(v[i],v[i+1])for i in range(4))for v in permutations(range(5))}
assert len(P5)==60
def code(t):return sum(1<<l for l,(i,j)in enumerate(pairs) if j<len(t) and adjacent(t[i],t[j]))
def root():
    generators=json.loads((R/'generators.json').read_text())
    for g in generators:
        assert sorted(g)==list(V) and all(adjacent(i,j)==adjacent(g[i],g[j]) for i,j in combinations(V,2))
    # All deterministic codes, quotiented only by genuine automorphisms.
    T={}
    for line in (R/'vertex.txt').read_text().splitlines():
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


h=Q(720,7619)
g=Q(197523360,24380792381)
alpha=1-g/h
def inequalities(cone=True):
    a=alpha if cone else 1
    T,lab,legal=root()
    N=[sum(1<<j for j in adj[i]) for i in V]
    patterns=[]
    for v in combinations(V,4):
        base=code(v); mask=sum(1<<i for i in v)
        A=2**20-1
        for i in v:A&=N[i]
        for k in range(16):
            if base+64*k in P5:patterns.append((mask,sum(((k>>s)&1)<<i for s,i in enumerate(v)),A))
    paths=[sum(1<<i for i in v)for v in combinations(V,5)if path(v)]
    reps=[]
    for i in V:
        r=[]
        for j,k in combinations([l for l in V if l!=i],2):
            base=code((i,i,j,k))+64
            for bits in range(4):
                z=base+bits*256
                if z in P5 or z+1 in P5:r.append(((1<<j)|(1<<k),(bits%2<<j)|(bits//2<<k),N[i]&N[j]&N[k]))
        for j in V:
            if j!=i and not adjacent(i,j):r.append((1<<j,1<<j,N[i]&N[j]))
        reps.append(r)
    full=(1<<20)-1
    for b in T:
        nxt=[lab[b^(1<<i)]for i in V]
        p=0;G=sum(b&s==s for s in paths)
        for mask,k,A in patterns:
            if b&mask==k:
                p+=1;G+=(A&b).bit_count()
        C=[]
        F=0
        for i,r in enumerate(reps):
            e=0;f=0
            for mask,k,A in r:
                if b&mask==k:
                    e+=1;f+=(A&b).bit_count()
            d=(N[i]&b).bit_count()
            if b in legal and (b^(1<<i)) in legal:
                assert d==9 and not e and not f
                F+=1+19*alpha+5*d if cone else 20
                C.append(0)
            else:
                F+=((b>>i)&1) if cone else 0
                C.append(alpha*e+Q(f,4)+(20*alpha+5+5*d)/120 if cone else e+Q(1,6))
        gap=h*20**4/24-a*p-(Q(G,4) if cone else 0)-h*F/480
        assert gap>=0 and ((not gap)==(b in legal or cone and b==full))
        yield b,gap,nxt,C
