"""Count seven-cycle anchors. Only nine-vertex patterns with at least one mismatched pair are needed."""
from itertools import combinations as C,permutations as P
from pathlib import Path
from math import comb
import numpy as np
import subprocess
import os
def bit(i,j):return 1 << (comb(max(i,j),2)+min(i,j))
def labels():
 edges=[{j,(j+1)%7}for j in range(7)]
 all_edges=list(map(set,C(range(8),2)))
 lab={}
 for h,e in enumerate(all_edges):
    mask=sum(1<<j for j,q in enumerate(edges)if e!=q and not e.isdisjoint(q))
    assert mask not in lab
    lab[mask]=h
    if e in edges:
        code=mask | (1<<edges.index(e))
        assert code not in lab
        lab[code]=h
 assert len(lab)==35
 return edges,lab,all_edges
def catalog():
 edges,lab,E=labels()
 cycle=sum(bit(i,(i+1)%7)for i in range(7))
 mask={sum(bit(p[i],p[(i+1)%7])for i in range(7)):p for p in P(range(7))}
 assert len(mask)==360
 def hits(t):
    g=sum(bit(i,j) for i,j in C(range(7),2) if t&bit(v[i],v[j]))
    if g not in mask:return
    p=mask[g]
    a=[lab.get(sum((1<<i) for i,b in enumerate(p) if t&bit(r,v[b]))) for r in f]
    return a
 tab=[]
 for s,i in lab.items():
    for u,j in lab.items():
        if i==j:continue
        g=cycle+(s<<21)+(u<<28)+int(E[i].isdisjoint(E[j]))*(1<<35)
        bad=0
        for f in C(range(9),2):
            v=sorted(set(range(9))-set(f))
            code=hits(g)
            if code is None or None in code:continue
            a,b=code
            if a!=b and bool(g&bit(*f))==E[a].isdisjoint(E[b]):bad+=1
        assert bad>=1
        row=[]
        for omit in range(9):
            p=[i for i in range(9)if i!=omit]
            row.append(sum(bit(i,j)for i,j in C(range(8),2)if g&bit(p[i],p[j])))
        tab.append([bad,*row])
 return np.array(tab,dtype='i8')
def info(H,mp):
 _,lab,_=labels()
 H=np.asarray(H,dtype='i8')
 assert len(H)==12346 and np.array_equal(mp[H],np.arange(len(H)))
 cycles={sum(bit(p[i],p[(i+1)%7])for i in range(7)):p for p in P(range(7))}
 r=np.zeros(len(H),dtype='i8');z=r.copy()
 for k in range(8):
    p=[i for i in range(8)if i!=k]
    g=sum(((H&bit(p[i],p[j]))!=0).astype('i8')*bit(i,j)for i,j in C(range(7),2))
    for i in np.flatnonzero(np.isin(g,list(cycles))):
        x=H[i];r[i]+=1
        t=sum(1<<j for j,h in enumerate(cycles[g[i]]) if x&bit(p[h],k))
        if t not in lab:z[i]+=1
 # The listed mismatch has a distinguished witness. Relabel the cycle and the two other points so that the witness is the last pair.
 y=catalog()
 t=np.unique(np.column_stack([y[:,0],np.sort(mp[y[:,1:]],axis=1)]),axis=0)
 assert len(t)==50
 assert len(y)==sum(a!=b for a in lab.values()for b in lab.values())
 print('C7',len(y),'mismatches,',len(t),'different (count,deck) rows')
 return r.astype(object),z.astype(object),t[:,1:],t[:,0].astype(object)
def eight_map(path,g6):
 source=Path(__file__).resolve().parents[1]/'nine/map.cpp'
 subprocess.run(['g++','-O3','-march=native','-std=c++17','-fopenmp',source,'-o',path/'map'],check=True)
 subprocess.run([path/'map','8',g6,path/'map8',path/'orbits'],check=True)
 return np.memmap(path/'map8',dtype='u2',mode='r')
def audit(path,g6,extra):
    src=Path(__file__).resolve().parent/'extend.cpp'
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp',src,'-o',path/'extend'],check=True)
    subprocess.run([path/'extend',g6,path/'map8',path/'obs8',path/'obs9'],check=True)
    r,z,deck,n=extra
    assert np.array_equal(np.loadtxt(path/'obs8',dtype='i8'),np.column_stack((r,z)))
    assert np.array_equal(np.loadtxt(path/'obs9',dtype='i8'),np.column_stack((n,deck)))
    print("All cycle counts and mismatching decks confirmed independently.",flush=True)
