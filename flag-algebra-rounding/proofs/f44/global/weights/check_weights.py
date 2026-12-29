"""Check the full homogeneous degree-six identity by integer arithmetic."""
import gzip,json
from pathlib import Path
from math import prod,factorial
from itertools import combinations_with_replacement as tuples
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from path20 import V,adjacent,path,Counter,combinations
if not __debug__: raise RuntimeError('Assertions required')
def group(gs):
    for g in gs:
        assert sorted(g)==list(V) and all(adjacent(g[i],g[j])==adjacent(i,j) for i,j in combinations(V,2))
    S={tuple(V)};todo=list(S)
    while todo:
        a=todo.pop()
        for g in gs:
            h=tuple(g[i] for i in a)
            if h not in S:S.add(h);todo.append(h)
    return S
def verify():
    d,c,gs,items,tau=json.loads(gzip.decompress(Path(__file__).with_name('weighted9.json.gz').read_bytes()))
    assert d>0 and c>0 and d%6000==0 and tau==9
    G=group(gs)
    assert len(G)==1440
    # Partition all degree-six monomials into orbits. Sum the target
    # coefficients orbit by orbit, multiplying the quintic by sum x_i.
    label={};rhs=[]
    for t in tuples(V,6):
        if t in label: continue
        O={tuple(sorted(g[i] for i in t)) for g in G}
        label.update(dict.fromkeys(O,len(rhs)))
        a=0
        for i in set(t):
            w=list(t);w.remove(i);m=Counter(w)
            a+=120*d//prod(factorial(h) for h in m.values())
            if len(m)==1:a-=d
            if len(m)==5 and path(w):a-=7619*(d//6)
        # Subtract 9/6000 * (20*sum(x_i^2)-S^2)*(S^2-sum(x_i^2))*S^2.
        # Label all six positions of the multiset before removing repetitions.
        count=0
        for i,j in combinations(range(6),2):
            count+=(20*(t[i]==t[j])-1)*sum(t[k]!=t[l] for k,l in combinations(set(range(6))-{i,j},2))
        divisor=prod(factorial(r) for r in Counter(t).values())
        assert (count*8)%divisor==0
        a-=(d//6000)*tau*(count*8//divisor)
        rhs.append(a*len(O))
    assert len(rhs)==272 and len(label)==177100
    print('group',len(G),'orbits',len(rhs),'monomials',len(label))
    assert [p for p,_,_ in items]==[[0,0],[0,1],[0,4],[0,9]]
    for pref,off,low in items:
        p=tuple(pref)
        Z=[t for t in tuples(V,2) if len(set(t+p))>1]
        n=len(Z)
        assert len(off)==len(low)==n*(n-1)//2
        # Reconstruct a symmetric zero-row-sum Gram matrix.
        A=[[0]*n for i in range(n)]
        for i in range(n):
            for j in range(i):
                A[i][j]=A[j][i]=off[i*(i-1)//2+j]
        for i,a in enumerate(A):
            a[i]=-sum(a)
            for j,u in enumerate(a):
                rhs[label[tuple(sorted(p+Z[i]+Z[j]))]]-=u
        # Leading principal minor /d minus LL^t /c^2 is strictly
        # diagonally dominant with positive diagonal.
        L=[low[i*(i+1)//2:(i+1)*(i+2)//2] for i in range(n-1)]
        margin=[0]*(n-1)
        for i,u in enumerate(L):
            for j in range(i+1):
                m=A[i][j]*c*c-d*sum(x*y for x,y in zip(u,L[j]))
                if i==j: margin[i]+=m
                else:
                    margin[i]-=abs(m);margin[j]-=abs(m)
        assert min(margin)>0
        print('prefix',p,'Gram dimension',n,'rank',n-1,'integer margin',min(margin))
    assert not any(rhs)
    print('all orbit sums match. Exact weight identity verified.')
    return G
if __name__=='__main__':verify()
