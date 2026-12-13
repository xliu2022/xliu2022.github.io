"""Choose a charged error pair and a matching for every multiple-error placement."""
from itertools import combinations,product
from fractions import Fraction as Q
from collections import defaultdict
from math import prod
from pathlib import Path
import gzip,json
import numpy as np
from scipy import sparse,optimize
ROOT=Path(__file__).resolve().parents[1]
pairs=list(combinations(range(6),2))
kinds=[(0,0),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(3,3)]
F={(0,1),(0,3),(0,4),(1,2),(1,5)}; upper=(.35,.18,.18,.35)
delta=.05;eps=.0001
def choices(colors):
    bad=[k for k,(i,j) in enumerate(pairs) if
         (colors[i]!=colors[j] or colors[i] in (0,3)) and ((abs(colors[i]-colors[j])==1)!=((i,j) in F))]
    if len(bad)<2:return {}
    vertices=set(sum((list(pairs[k]) for k in bad),[]));n=len(vertices)
    components=[];left=set(vertices)
    while left:
        component={left.pop()}
        for _ in range(5):
            for k in bad:
                if component.intersection(pairs[k]):component.update(pairs[k])
        left-=component;components.append(component)
    free=prod(upper[colors[i]] for i in range(6) if i not in vertices)
    best={}
    for s in range(1,4):
        for M in combinations(bad,s):
            covered=set(sum((list(pairs[k]) for k in M),[]))
            if len(covered)!=2*s or any(not c&covered for c in components):continue
            value=90*free*delta**(n-2*s)*eps**(s-1)*prod(1+(colors[pairs[k][0]]==colors[pairs[k][1]]) for k in M)
            for k in M:
                i,j=pairs[k];kind=kinds.index(tuple(sorted((colors[i],colors[j]))))
                if kind not in best or value<best[kind][0]:best[kind]=(value,k,list(M))
    return best
def main():
    table={};categories=defaultdict(list)
    for idx,t in enumerate(product(range(4),repeat=6)):
        opt=choices(t)
        if opt:
            key=tuple((k,round(v[0],14)) for k,v in sorted(opt.items()))
            table[idx]=opt;categories[key].append(idx)
    num=sum(map(len,categories));eq=sparse.lil_matrix((len(categories),num+1));ineq=sparse.lil_matrix((8,num+1));pos=0
    a=.32;b=.15;g=np.array([360*b*b*a*a,360*a**3*b,360*a**3*b,720*a*a*b*b,180*a**4,360*a**3*b,360*a**3*b,360*a*a*b*b])
    gains=np.array([0,0,360*.18**4,0,0,360*.18**4,0,0]);margin=(1-delta/b-24*eps)*g-gains
    for h,(key,ids) in enumerate(categories.items()):
        for typ,c in key:eq[h,pos]=1;ineq[typ,pos]=c*len(ids);pos+=1
    ineq[:,-1]=-np.ones((8,1));obj=np.zeros(num+1);obj[-1]=1.
    fit=optimize.linprog(obj,A_ub=ineq.tocsr(),b_ub=margin,A_eq=eq.tocsr(),b_eq=np.ones(len(categories)),bounds=[(0,None)]*num+[(None,None)],method='highs')
    assert fit.success
    records={};pos=0;den=10**7
    for key,ids in categories.items():
        w=fit.x[pos:pos+len(key)];pos+=len(key)
        v=np.maximum(0,np.floor(w*den).astype('int64'));v[int(np.argmax(w))]+=den-int(sum(v))
        assert min(v)>=0 and sum(v)==den
        for idx in ids:records[idx]=[[int(n),*table[idx][kind][1:]] for n,(kind,_) in zip(v,key) if n]
    data=dict(denominator=den,placements=records)
    with gzip.GzipFile(str(ROOT/'certificates/repair-flow.json.gz'),'wb',mtime=0) as f:f.write(json.dumps(data,separators=(',',':')).encode())
    print('placements',len(records),'categories',len(categories),'numerical minimum margin',-fit.fun)
if __name__=='__main__':main()
