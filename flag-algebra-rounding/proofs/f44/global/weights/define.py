import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import V,adjacent,path,Counter,combinations
from fractions import Fraction as Q
from itertools import combinations_with_replacement as tuples
from math import prod,factorial
gs=[[1,0,2,4,3,5,7,6,8,10,9,11,13,12,14,16,15,17,18,19],[2,0,1,5,3,4,8,6,7,11,9,10,14,12,13,17,15,16,18,19],[3,0,6,4,1,7,5,2,8,12,9,15,13,10,16,14,11,17,18,19],[17,0,16,4,18,5,11,6,10,8,9,7,13,19,14,2,15,1,3,12]]
h=Q(720,7619)
g=Q(197523360,24380792381)
def group():
    for u in gs:
        assert sorted(u)==list(V) and all(adjacent(u[i],u[j])==adjacent(i,j) for i,j in combinations(V,2))
    S={tuple(V)};todo=list(S)
    while todo:
        a=todo.pop()
        for u in gs:
            v=tuple(u[i] for i in a)
            if v not in S:S.add(v);todo.append(v)
    assert len(S)==1440
    return S
def coeff(t,L,pen):
    m=Counter(t)
    c=Q(720,prod(factorial(z) for z in m.values()))
    a=(L+g/h)*c
    if len(m)==1:a-=g/h
    for i in set(t):
        w=list(t);w.remove(i);l=Counter(w)
        if len(l)==1:
            a-=L
            if adjacent(i,w[0]):a-=6
        if len(l)==5 and path(w):
            a-=120*L/h
            if all(adjacent(i,j) for j in w):a-=720/h
    count=0
    for i,j in combinations(range(6),2):
        count+=(20*(t[i]==t[j])-1)*sum(t[k]!=t[b] for k,b in combinations(set(range(6))-{i,j},2))
    return a-pen*c*count/90
def problem(L,pen):
    G=group()
    label={};rhs=[];names=[]
    for t in tuples(V,6):
        if t in label: continue
        O={tuple(sorted(u[i] for i in t)) for u in G}
        label.update(dict.fromkeys(O,len(rhs)))
        names.append(t)
        rhs.append(coeff(t,L,pen)*len(O))
    assert len(label)==177100 and len(rhs)==272 and sum(rhs)==0
    out=[]
    for p in [(0,0),(0,1),(0,4),(0,9)]:
        Z=[t for t in tuples(V,2) if len(set(t+p))>1]
        out.append([[label[tuple(sorted(p+a+b))] for b in Z] for a in Z])
    return out,rhs,names
