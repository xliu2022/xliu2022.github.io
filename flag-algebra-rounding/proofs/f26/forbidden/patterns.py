"""Induced witness counts from the edge lists, including all single toggles of Petersen."""
from itertools import combinations,permutations
from math import comb,factorial
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json,argparse
ROOT=Path(__file__).resolve().parents[1];HERE=ROOT/'forbidden'
PATTERNS={'P6':(6,((0,1),(1,2),(2,3),(3,4),(4,5))), 'bull':(5,((0,1),(1,2),(0,2),(0,3),(1,4))), 'house':(5,((0,1),(1,2),(2,3),(0,3),(1,4),(2,4))), 'F26':(6,((0,1),(0,2),(0,5),(1,3),(4,5)))}
LABELS=list(combinations(range(5),2));EDGES={e for e in combinations(range(10),2) if not set(LABELS[e[0]])&set(LABELS[e[1]])}
Z6=F('0.273375');Z5=F('0.405');L=F(480,11111);T=L+F(259514,10**13)
def bit(i,j):
    i,j=sorted((i,j));return 1<<(j*(j-1)//2+i)
def mask(edges):return sum(bit(i,j) for i,j in edges)
def parse(g):
    n=ord(g[0])-63;return sum(1<<i for i in range(comb(n,2)) if ((ord(g[1+i//6])-63)>>(5-i%6))&1)
def prepare(k):
    data={}
    for name,(n,edges) in PATTERNS.items():
        if n!=k:continue
        for p in permutations(range(k)):data[mask((p[i],p[j]) for i,j in edges)]=name
    return data
ORB={k:prepare(k) for k in (5,6)}
def subid(g,s):return sum(1<<(j*(j-1)//2+i) for j,v in enumerate(s) for i,u in enumerate(s[:j]) if g&bit(u,v))
def classify(g,n):
    return {name:[s for s in combinations(range(n),k) if ORB[k].get(subid(g,s))==name] for name,(k,_) in PATTERNS.items()}
def census():
    base=mask(EDGES);before=classify(base,10);out={};witnesses={}
    for name,(k,edges) in PATTERNS.items():
        es=mask(edges)
        for m in range(2,k):
            for b in combinations(range(k),m):assert any(len({bool(es&bit(i,j)) for j in b})==2 for i in set(range(k))-set(b)),(name,b)
    assert [len(before[n]) for n in PATTERNS]==[0,0,0,60]
    for ij in combinations(range(10),2):
        ty='missing' if ij in EDGES else 'extra';after=classify(base^bit(*ij),10);v=[len(after[n]) for n in ('P6','bull','house')]
        assert v==([12,0,0] if ty=='missing' else [4,6,2]);out[ty]=v
        for name in ('P6','bull','house'):
            assert all(set(ij)<=set(s) for s in after[name]);witnesses[ij,name]=after[name]
    return out,witnesses

def write_table(file):
    # Precompute for each fixed subset the projected contributions of the five graph6 chunks.
    graphs=(ROOT/'source/hosts.g6').read_text().splitlines();plans={}
    for k in (5,6):
        proj=[]
        for s in combinations(range(8),k):
            lut=[[subid(z<<(6*b),s) for z in range(64)] for b in range(5)];proj.append(lut)
        plans[k]=proj
    with file.open('w') as fp:
        for name in graphs:
            g=parse(name);a,b,c,d,e=[(g>>(6*i))&63 for i in range(5)];cnt=Counter()
            for k,tabs in plans.items():
                for t,u,v,w,z in tabs:cnt[ORB[k].get(t[a]|u[b]|v[c]|w[d]|z[e])]+=1
            print(name,*[cnt[h] for h in PATTERNS],file=fp)
    old=[s.split()[:2] for s in (ROOT/'seed/F26-kernel.txt').read_text().splitlines()];assert len(old)==len(graphs)==12346
    for row,(h,n) in zip(file.read_text().splitlines(),old):a=row.split();assert a[0]==h and 2*int(a[4])==int(n)
def scores(file=None):
    file=file or HERE/'patterns.tsv';return [F(int(v[1]),28)/Z6+(F(int(v[2])+int(v[3]),56))/Z5 for v in (s.split() for s in file.read_text().splitlines())]
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();print(census()[0],flush=True);write_table(a.out)
