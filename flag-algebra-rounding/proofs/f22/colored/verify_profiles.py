"""Independent, integer-only proof covering mass and rooted-neighborhood intervals."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations
from functools import lru_cache
from math import factorial,prod
from pathlib import Path
import argparse,json
ROOT=Path(__file__).resolve().parents[1]
S=3*10**6*2**18
def enum_terms():
    # Put the root last. Enumerate all distinct labelled induced double stars;
    # the other five colors may be sorted, then weighted by their orbit size.
    F=[(0,1),(0,3),(0,4),(1,2),(1,5)]
    labelled={frozenset(tuple(sorted((p[i],p[j]))) for i,j in F) for p in permutations(range(6))}
    assert len(labelled)==90
    table=Counter();phantom=Counter()
    for c in combinations_with_replacement(range(4),5):
        n=tuple(c.count(j) for j in range(4));w=factorial(5)//prod(factorial(i) for i in n)
        for edges in labelled:
            if any(((i,j) in edges)!=(abs(c[i]-c[j])==1) for i,j in combinations(range(5),2)
                   if c[i]!=c[j] or c[i] not in (1,2)):continue
            k=tuple(sum((i,5) in edges for i in range(5) if c[i]==j) for j in range(4))
            table[n,k]+=w
            if (n,k) in (((1,2,0,2),(1,0,0,2)),((2,0,2,1),(2,0,0,1))):
                middle=1 if n[1] else 2
                u,v=[i for i in range(5) if c[i]==middle]
                assert (u,v) not in edges
                phantom[middle]+=w
    assert phantom=={1:30,2:30}
    rows=[]
    for line in (ROOT/'colored/root-terms.tsv').read_text().splitlines():
        w,*v=map(int,line.split());rows.append(((tuple(v[:4]),tuple(v[4:])),w))
    assert len(rows)==14 and dict(rows)==table
    return list(table.items())
def ceildiv(n,d):return -(-n//d)
@lru_cache(maxsize=160000)
def factor(n,k,m,ql,qr):
    # Exact maximum of x^n q^k(1-q)^(n-k) on [0,m/S] x [ql/S,qr/S].
    if n==0:return S
    assert S*k%n==0
    q=min(qr,max(ql,S*k//n))
    return ceildiv(m**n*q**k*(S-q)**(n-k),S**(2*n-1))
def verify(terms):
    w=(2,1,1,2);r=tuple(S*j//6 for j in w);rho=S//10000
    potential=[];slices=[[] for _ in range(4)]
    for (n,k),mult in terms:
        key=[]
        for j in range(4):
            if n[j]:
                nk=(n[j],k[j])
                if nk not in slices[j]:slices[j].append(nk)
                key.append((j,slices[j].index(nk)))
        own=next((j for j in (1,2) if n[j]==5),-1)
        potential.append((key,mult,own))
    def reason(box):
        lo=[i for i,j in box[:3]];hi=[j for i,j in box[:3]]
        lo.append(max(32*S//100,S-sum(hi)));hi.append(min(35*S//100,S-sum(lo[:3])))
        if hi[3]<lo[3]:return 'mass'
        ep=rho-sum(max(0,l-v,v-h)**2 for l,h,v in zip(lo,hi,r))//S
        if ep<0:return 'mass'
        ql=[i for i,j in box[3:]];qh=[j for i,j in box[3:]]
        for i in range(4):
            if sum(hi[j]*(S-ql[j] if abs(i-j)==1 else qh[j]) for j in range(4) if i!=j or i in (0,3))<S*S//20:
                return 'profile'
        sum_cross=hi[0]*hi[1]+hi[1]*hi[2]+hi[2]*hi[3]
        internal=(29*S//100-2*ep)*S**3-2*sum_cross*S**2
        internal-=sum(hi[j]**2*(S**2-(S-qh[j])**2) for j in (1,2))
        left,right=lo[0]*ql[0],lo[3]*ql[3]
        correction=30*left*right*min(left,right)*max(0,internal)//S**9
        values=[[factor(n,k,hi[j],ql[j],qh[j]) for n,k in arr] for j,arr in enumerate(slices)]
        allsum=0;ownval=[0]*4
        for key,mult,own in potential:
            value=ceildiv(mult*prod(values[j][t] for j,t in key),S**(len(key)-1))
            allsum+=value
            if own>=0:ownval[own]+=value
        if allsum-correction+20*ep<61731*S//10**6:return 'density'
        for i in range(4):
            top=30*w[i]*prod(lo[j]**(w[j]-(j==i)) for j in range(4))//S**4
            if top+correction-(allsum-ownval[i])>40*ep:return 'replacement'
        return None
    initial=tuple([(32*S//100,35*S//100),(15*S//100,18*S//100),(15*S//100,18*S//100)]+[(0,S)]*4)
    stack=[(initial,0)];counts=Counter();depth=0;total=0
    while stack:
        box,d=stack.pop();depth=max(depth,d);total+=1
        why=reason(box)
        if why:counts[why]+=1;continue
        j=max(range(7),key=lambda i:(box[i][1]-box[i][0])*(12 if i<3 else 1))
        l,h=box[j];m=(l+h)//2
        if not l<m<h or d>=100:raise ValueError(('unresolved',box))
        stack.append((box[:j]+((m,h),)+box[j+1:],d+1));stack.append((box[:j]+((l,m),)+box[j+1:],d+1))
    assert total==2*sum(counts.values())-1
    return dict(cost_ceiling='1/10000',minimum_edge_density='29/100',maximum_error_degree='1/20',
                density_threshold='61731/1000000',terms=len(terms),phantom_multiplicities=[30,30],
                nodes=total,max_depth=depth,closures=counts,unresolved=0,scale=S)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path);a=p.parse_args()
    result=json.dumps(verify(enum_terms()),indent=2)+'\n';print(result,end='')
    if a.output:a.output.write_text(result)
