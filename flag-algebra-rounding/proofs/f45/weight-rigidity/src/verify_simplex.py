"""Verify the coefficient identity directly from the 27-line incidence graph and rational matrices."""
from collections import Counter
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from math import factorial,prod,comb
from pathlib import Path
import argparse,gzip,json
from verify_occupancy import verify as verify_occupancy
def check_positive(Q):
    """Bareiss elimination. Each successive pivot is a leading principal minor."""
    A=[r[:] for r in Q]
    prev=1
    for i in range(len(A)):
        pivot=A[i][i]
        assert pivot>0
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                a,b=divmod(pivot*A[j][k]-A[j][i]*A[i][k],prev)
                assert b==0
                A[j][k]=a
        prev=pivot

ROOT=Path(__file__).resolve().parents[1]
def main():
    source=ROOT/'certificates';target=json.loads(gzip.decompress((ROOT/'certificates/masses-1-200.json.gz').read_bytes()))
    assert target['case']==45 and target['degree']==6 and len(target['grams'])==19
    c=F(target['c']);assert c==F(1,200)
    pairs=list(combinations(range(6),2))
    def edge(i,j):
        if i==j:return False
        if i>j:i,j=j,i
        if j<12:return i//6!=j//6 and i%6!=j%6
        if i<12:return i%6 in pairs[j-12]
        return not set(pairs[i-12])&set(pairs[j-12])
    def is_target(b):
        if len(set(b))!=6:return False
        nodes=list(range(6));deg=[sum(edge(b[i],b[j]) for j in nodes) for i in nodes]
        # The graph is a 4-cycle with one leaf on each of two adjacent cycle vertices.
        core=[i for i in nodes if deg[i]>=2];hubs=[i for i in nodes if deg[i]==3]
        return sorted(deg)==[1,1,2,2,3,3] and edge(b[hubs[0]],b[hubs[1]]) and all(sum(edge(b[i],b[j]) for j in core)==2 for i in core)
    meta,*gens=[list(map(int,r.split())) for r in (source/'gens45.txt').read_text().splitlines()]
    n=27;assert meta==[n,len(gens)] and all(sorted(g)==list(range(n)) and all(edge(i,j)==edge(g[i],g[j]) for i,j in combinations(range(n),2)) for g in gens)
    def orbits(d):
        lookup={}; reps=[];sizes=[]
        for r in combinations_with_replacement(range(n),d):
            if r in lookup:continue
            h=len(reps);reps.append(r);stack=[r];lookup[r]=h;size=0
            while stack:
                t=stack.pop();size+=1
                for g in gens:
                    v=tuple(sorted(map(g.__getitem__,t)))
                    if v not in lookup:lookup[v]=h;stack.append(v)
                    else:assert lookup[v]==h
            sizes.append(size)
        assert len(lookup)==comb(n+d-1,d)
        return reps,sizes,lookup
    reps,sz,ids=orbits(6);alpha,_,_=orbits(4)
    assert len(reps)==145 and len(alpha)==19
    assert verify_occupancy(source,reps,ids,edge)==184
    actual=[F(0) for _ in reps]
    for a,block in zip(alpha,target['grams']):
        active=[i for i in range(n) if len(set(a))!=1 or i!=a[0]];m=len(active)-1
        v=block['upper'];den=int(block['denominator'])
        assert m==block['dimension'] and len(v)==m*(m+1)//2 and den>0
        Q=[[0]*m for _ in range(m)]
        for (i,j),u in zip(combinations_with_replacement(range(m),2),v):Q[i][j]=Q[j][i]=int(u)
        check_positive(Q)
        add=[0]*len(reps);anchor=active[-1]
        for i in range(m):
            for j in range(m):
                w=int(Q[i][j]);x,y=active[i],active[j]
                for h,k,sgn in ((x,y,1),(x,anchor,-1),(anchor,y,-1),(anchor,anchor,1)):
                    add[ids[tuple(sorted(a+(h,k)))]]+=w*sgn
        for h,w in enumerate(add):actual[h]+=F(w,den)
    L=F(345600,7174453);norm=comb(6,2)*comb(4,2)
    for a,orbit,have in zip(reps,sz,actual):
        freq=Counter(a);mult=720//prod(factorial(k) for k in freq.values());penalty=0
        for i,j in combinations(range(6),2):
            if a[i]==a[j]:continue
            for k,h in combinations([v for v in range(6) if v not in (i,j)],2):
                penalty+=n*(a[k]==a[h])-1
        want=orbit*mult*(L*(len(freq)>1)-int(is_target(a))-c*F(penalty,norm));assert have==want,(a,have,want)
    return dict(degree=6,coefficient_orbits=len(reps),monomials=sum(sz),positive_definite_blocks=len(alpha),proved_penalty=str(c))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);args=p.parse_args();s=json.dumps(main(),indent=2)+'\n';print(s,end='')
    if args.out:args.out.write_text(s)
