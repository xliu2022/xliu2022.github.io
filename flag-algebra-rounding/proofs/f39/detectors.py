"""Induced witnesses and eight-point coefficients, with ordinary unlabelled normalization."""
from itertools import combinations, permutations, product
from math import comb
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import numpy as np

ROOT=Path(__file__).resolve().parent
OLD=ROOT

def bit(i,j):
    return 1 << (comb(max(i,j),2)+min(i,j))

def induced(g,vs):
    return sum(bool(g & bit(v,w))*bit(i,j) for j,w in enumerate(vs) for i,v in enumerate(vs[:j]))

def orbit(n,edges):
    return {sum(bit(p[i],p[j]) for i,j in edges) for p in permutations(range(n))}

CYCLE_EDGES=[(0,1),(1,2),(2,3),(3,0)]
CYCLE=sum(bit(i,j) for i,j in CYCLE_EDGES)
P4=orbit(4,[(0,1),(1,2),(2,3)])
CLAW=orbit(4,[(0,1),(0,2),(0,3)])
WHEEL=orbit(5,CYCLE_EDGES+[(4,i) for i in range(4)])
CYCLES=orbit(4,CYCLE_EDGES)
F=orbit(6,[(0,1),(0,2),(1,2),(0,3),(0,4),(3,4)])
DETECT=[(4,P4),(4,CLAW),(5,WHEEL)]

def graphs(n):
    f='hosts.g6' if n==8 else f'h{n}.g6'
    return [sum(((g[1+k//6]-63)>>(5-k%6)&1)<<k for k in range(comb(n,2)))
            for g in (OLD/f).read_bytes().splitlines()]

def witness(g,n,forced):
    return tuple(sum(set(forced)<=set(vs) and induced(g,vs) in target
                     for vs in combinations(range(n),size)) for size,target in DETECT)

def checks():
    single={}
    allowed=[0]+[15^(1<<r) for r in range(4)]
    for u in range(16):
        row=witness(CYCLE+(u<<6),5,[4])
        assert (sum(row)==0)==(u in allowed)
        single[str(u)]=row
    pairs=Counter()
    for u,v in product(allowed,repeat=2):
        if u==v==0:continue
        if not u or not v:
            typ='outside';right=0
        else:
            i=(15^u).bit_length()-1;j=(15^v).bit_length()-1
            typ='same' if i==j else ('adjacent' if (i-j)%2 else 'opposite')
            right=typ!='opposite'
        g=CYCLE+(u<<6)+(v<<10)
        assert sum(witness(g+right*bit(4,5),6,[4,5]))==0
        row=witness(g+(1-right)*bit(4,5),6,[4,5])
        assert row=={'outside':(2,1,0),'same':(0,2,1),'adjacent':(3,0,0),'opposite':(1,0,2)}[typ]
        pairs[typ]+=1
    for k,target in DETECT:
        for parts in product(range(8),repeat=k):
            g=sum(bit(i,j) for j in range(k) for i in range(j)
                  if parts[i]==parts[j] or (parts[i]//4==parts[j]//4 and parts[i]//2!=parts[j]//2))
            assert g not in target
    return single,dict(pairs)

def gallery(n):
    """Columns C4, P4, claw, wheel, invalid marks, wrong regular pairs, counts of j regular marks.
    The final k+1 columns count a C4 root and an unordered j-set of non-marked (non-core) extensions.
    """
    g=np.array(graphs(n),dtype='i8')
    def edge(i,j): return (g & bit(i,j))!=0
    def degrees(vs):
        return np.array([sum(edge(v,w).astype('i8') for w in vs if w!=v) for v in vs])
    h=np.zeros((len(g),6+n-3),dtype='i8')
    for vs in combinations(range(n),5):
        d=degrees(vs)
        h[:,3]+=((d==4).sum(axis=0)==1)&((d==3).sum(axis=0)==4)
    for vs in combinations(range(n),4):
        d=degrees(vs)
        c=(d==2).all(axis=0)
        h[:,0]+=c;h[:,1]+=((d==1).sum(axis=0)==2)&((d==2).sum(axis=0)==2)
        h[:,2]+=((d==1).sum(axis=0)==3)&((d==3).sum(axis=0)==1)
        tail=sorted(set(range(n))-set(vs))
        signatures=np.array([sum(edge(v,w).astype('i8')<<i for i,w in enumerate(vs)) for v in tail])
        marks=np.isin(signatures,[7,11,13,14]);zeros=(signatures==0);bad=~(marks|zeros)
        h[:,4]+=c*bad.sum(axis=0)
        for i,j in combinations(range(len(tail)),2):
            constrained=(~bad[i])&(~bad[j])&~(zeros[i]&zeros[j])
            pred=(marks[i]&marks[j]&(signatures[i]==signatures[j]))
            for k,l in combinations(range(4),2):
                pk,pl=(15^(1<<k)),(15^(1<<l))
                match=((signatures[i]==pk)&(signatures[j]==pl))|((signatures[i]==pl)&(signatures[j]==pk))
                pred |=match & edge(vs[k],vs[l])
            h[:,5]+=c & constrained & (pred!=edge(tail[i],tail[j]))
        nout=(~marks).sum(axis=0)
        for j in range(n-3):
            ct=np.array([comb(k,j) if k>=j else 0 for k in range(n-3)])
            h[:,6+j]+=c*ct[nout]
    return h

def check_detector_bound():
    # Multiply the two sides of the six-vertex flag inequality by 15.
    h=gallery(6)
    assert len(h)==156 and np.all(h[:,4]+h[:,5]<=h[:,1]+3*h[:,2]+h[:,3])
    return int((h[:,4]+h[:,5]==h[:,1]+3*h[:,2]+h[:,3]).sum())

def actual_repairs(hosts):
    """All profiles except degree three are outside; count erroneous unordered test pairs."""
    g=np.asarray(hosts,dtype='i8')
    def edge(i,j):return (g&bit(i,j))!=0
    score=np.zeros(len(g),dtype='i8')
    for vs in combinations(range(8),4):
        adj=np.array([[edge(i,j) if i!=j else np.zeros(len(g),dtype=bool) for j in vs] for i in vs])
        cycle=(adj.sum(axis=1)==2).all(axis=0)
        tail=sorted(set(range(8))-set(vs))
        codes=np.array([[edge(v,j) for j in vs] for v in tail])
        mark=codes.sum(axis=1)==3
        miss=codes.argmin(axis=1)
        for i,j in combinations(range(4),2):
            want=mark[i]&mark[j]&((miss[i]==miss[j])|adj[miss[i],miss[j],np.arange(len(g))])
            score+=cycle&(mark[i]|mark[j])&(want!=edge(tail[i],tail[j]))
    return score

if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path);a=p.parse_args()
    one,two=checks()
    print('single',one,'pair multiplicities',two)
    for n in [6,8]:
        h=gallery(n)
        if a.work:np.savetxt(a.work/f'gallery{n}.txt',h,fmt='%d')
