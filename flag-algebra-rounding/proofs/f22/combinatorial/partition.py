"""Exact four-color refinement and an independent edit-cost oracle."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from itertools import combinations,product
from fractions import Fraction as Q

def error(i,j,edge):
    return not(i==j and i in (1,2)) and (abs(i-j)==1)!=bool(edge)
def full_cost(rows,colors):
    n=len(colors);mass=[colors.count(j) for j in range(4)];s=(2,1,1,2)
    # 36 n^2 Psi.
    return 36*sum(error(colors[i],colors[j],(rows[i]>>j)&1) for i,j in combinations(range(n),2))+sum((6*m-n*x)**2 for m,x in zip(mass,s))
def refine(rows,colors):
    colors=list(colors);n=len(colors);s=(2,1,1,2)
    counts=[colors.count(i) for i in range(4)]
    adj=[[sum((r>>j)&1 for j in range(n) if colors[j]==k) for k in range(4)] for r in rows]
    def bad(v,i):
        return sum((counts[j]-(colors[v]==j)-adj[v][j] if abs(i-j)==1 else adj[v][j]) for j in range(4) if not(i==j and i in (1,2)))
    def move(v,i,j):
        return 36*(bad(v,j)-bad(v,i))+12*((6*counts[j]-n*s[j])-(6*counts[i]-n*s[i]))+72
    while True:
        changed=False
        for v,i in enumerate(colors):
            choices=[(move(v,i,j),j) for j in range(4) if j!=i]
            change,j=min(choices)
            if change>=0:continue
            counts[i]-=1;counts[j]+=1;colors[v]=j
            neighbors=rows[v]
            while neighbors:
                low=neighbors&-neighbors;u=low.bit_length()-1;neighbors-=low
                adj[u][i]-=1;adj[u][j]+=1
            changed=True
        if not changed:return colors

def verify_moves():
    checks=0;endpoints=0
    for n in (2,3,4):
        edges=list(combinations(range(n),2));s=(2,1,1,2)
        for mask in range(1<<len(edges)):
            rows=[0]*n
            for k,(u,v) in enumerate(edges):
                if mask>>k&1:rows[u]|=1<<v;rows[v]|=1<<u
            for start in product(range(4),repeat=n):
                a=list(start);base=full_cost(rows,a);cnt=[a.count(j) for j in range(4)]
                for v,i in enumerate(a):
                    def err(k):return sum(error(k,a[u],rows[v]>>u&1) for u in range(n) if v!=u)
                    for j in range(4):
                        if j==i:continue
                        a[v]=j;end=full_cost(rows,a);a[v]=i
                        change=36*(err(j)-err(i))+12*(6*(cnt[j]-cnt[i])-n*(s[j]-s[i]))+72
                        assert end-base==change;checks+=1
                end=refine(rows,a);bound=full_cost(rows,end)
                assert bound<=base
                for v,i in enumerate(end):
                    for j in range(4):
                        b=end.copy();b[v]=j;assert full_cost(rows,b)>=bound
                endpoints+=1
    return {'single_moves':checks,'initial_partitions':endpoints}
if __name__=='__main__':
    import json
    print(json.dumps(verify_moves(),indent=2))
