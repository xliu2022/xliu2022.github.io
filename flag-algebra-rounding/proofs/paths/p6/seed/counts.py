"""Host table, using ordered wrong pairs and classifying from just the cycle."""
import numpy as np
from itertools import permutations,combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def bit(i,j):
    assert i!=j
    return 1<<(max(i,j)*(max(i,j)-1)//2+min(i,j))
def read(s):
    return sum((1<<i) for i in range(28) if (s[1+i//6]-63)&(32>>i%6))
def edges(n):
    return [(i,j) for j in range(n) for i in range(j)]
def sub(g,c):
    return sum(((g&bit(c[i],c[j]))!=0)*bit(i,j) for i,j in edges(len(c)))
def prism(i,j):
    return int(abs(i-j)==5 or (i//5==j//5 and abs(i-j) in (1,4)))
def signature(use_leaf=False):
    enc=np.full(64 if use_leaf else 32,10,int)
    for i in range(10):
        for b in (0,1):
            value=sum((b if j==i else prism(i,j))<<j for j in range(5+int(use_leaf)))
            assert enc[value] in (10,i)
            enc[value]=i
    assert (enc<10).sum()==15+int(use_leaf)
    return enc
def census():
    H=np.array([read(s) for s in (ROOT/'data/hosts.g6').read_bytes().splitlines()])
    assert len(H)==12346
    P=np.zeros((len(H),7),dtype='i8')
    for k in [6,7]:
        orbit={sum(bit(p[i],p[i+1])for i in range(k-1))+(bit(p[k-1],p[0]) if k==7 else 0)
               for p in permutations(range(k))}
        assert len(orbit)==360
        for S in combinations(range(8),k):
            P[:,k-6]+=np.isin(sub(H,S),list(orbit))
    positions={}
    for p in permutations(range(6)):
        code=sum(bit(p[i],p[j])*prism(i,j) for i,j in edges(6))
        positions[code]=p
    assert len(positions)==360
    allcodes=signature()
    a=np.array([[prism(i,j) for j in range(11)] for i in range(11)])
    for S in combinations(range(8),6):
        g=sub(H,S);tail=sorted(set(range(8))-set(S))
        for code,p in positions.items():
            hit=np.flatnonzero(g==code)
            if not len(hit):continue
            u,v=[allcodes[sum(((H[hit]&bit(i,S[p[j]]))!=0)<<j for j in range(5))] for i in tail]
            ok=(u<10)&(v<10)
            wrong=ok&(u!=v)&(a[u,v]!=((H[hit]&bit(*tail))!=0))
            eq=ok&(u==v)
            P[hit,2:]+=np.column_stack((np.ones(len(hit),int),(u==10).astype(int)+(v==10),
                                        wrong,10*eq-ok,((u>=5)&(v>=5)&ok)*(5*eq-1+5*wrong)))
    return P
def columns(P):
    # p(P6)=P0/28, p(R)=P2/28. Ordered wrong pairs on the two free positions.
    val=200000*P[:,4]+120000*P[:,3]+20000*P[:,5]-3*P[:,2]
    return np.column_stack((P,val))
if __name__=='__main__':
    names=(ROOT/'data/hosts.g6').read_text().splitlines()
    with (ROOT/'data/observables.tsv').open('w') as out:
        for g,row in zip(names,columns(census())):print(g,*row,sep='\t',file=out)
