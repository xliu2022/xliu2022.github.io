"""Conditional root bounds obtained by completing up to five internal vertices exactly."""
from model import edges,template,ROOT
from itertools import permutations,combinations,combinations_with_replacement
from collections import Counter
from math import factorial,prod
from pathlib import Path
import json,sys,numpy as np

def position(i,j):return j*(j-1)//2+i if i<j else i*(i-1)//2+j
def tables(case):
    # Root is vertex 5; build all 360 labelled masks and then enumerate by sorted color occupancy.
    F=edges(case);valid={sum(1<<position(p[i],p[j]) for i,j in F) for p in permutations(range(6))}
    assert len(valid)==360
    out=[]
    for c in combinations_with_replacement(range(6),5):
        n=[c.count(i) for i in range(6)];mult=factorial(5)//prod(factorial(v) for v in n)
        fixed=0;free=[]
        for u,v in combinations(range(5),2):
            a=template(case,c[u],c[v]);b=1<<position(u,v)
            if a<0:free.append(b)
            elif a:fixed+=b
        assignments=[fixed]
        for u in free:assignments.extend([w|u for w in assignments])
        # Bit j is one if this completion gives F with root adjacency pattern j.
        truth={m:sum(1<<j for j in range(32) if m|(j<<10) in valid) for m in assignments}
        # Which completions permit each root row?
        rows=[sum(1<<j for j,m in enumerate(assignments) if (truth[m]>>v)&1) for v in range(32)]
        canonical={(i,v):sum(((((v>>u)&1) if template(case,i,k)<0 else template(case,i,k))<<u) for u,k in enumerate(c)) for i in range(6) for v in range(32)}
        combined={}
        for v in range(32):
            k=tuple(sum((v>>h)&1 for h in range(5) if c[h]==j) for j in range(6));status=[]
            old=rows[v];full=(1<<len(assignments))-1
            for i in range(6):
                new=rows[canonical[i,v]]
                status.append(-1 if old&~new else 1 if new==full and old==0 else 0)
            line=(int(bool(old)),*status)
            if k in combined:assert combined[k][1]==line;combined[k][0]+=1
            else:combined[k]=[1,line]
        for k,(cnt,coef) in combined.items():
            if any(coef):out.append([n,k,mult*cnt,list(coef)])
    return out
def write(case):
    data=tables(case);p=ROOT/f'local/F{case}-root.tsv'
    with p.open('w') as f:
        for n,k,m,co in data:print(*n,*k,m,*co,file=f)
    print(case,len(data),sum(k[3][0]>0 for k in data),[sum(k[3][i]!=0 for k in data) for i in range(1,7)])
def evaluate(case):
    from itertools import product
    D=np.loadtxt(ROOT/f'local/F{case}-root.tsv',dtype=int);n,k=D[:,:6],D[:,6:12];weights=D[:,12,None]*D[:,13:];masses=np.array([1/9]*3+[2/9]*3)
    val=weights*np.prod(masses**n,axis=1)[:,None]
    def score(x):
        v=np.sum(val*np.prod(x**k*(1-x)**(n-k),axis=1)[:,None],axis=0)
        dist=[sum(masses[j]*abs(t-x[j]) for j in range(6) if (t:=template(case,i,j))>=0) for i in range(6)]
        return min(dist),v[0],max(v[1:]),v
    bad=[]
    for p in product((0.,.5,1.),repeat=6):
        d,h,top,vs=score(np.array(p))
        if d>.001:bad.append((max(top,.065031104299-h),p,d,h,top))
    print('hard profiles on half grid',sorted(bad)[:6],flush=True)
if __name__=='__main__':
    for f in (34,62):write(f);evaluate(f)
