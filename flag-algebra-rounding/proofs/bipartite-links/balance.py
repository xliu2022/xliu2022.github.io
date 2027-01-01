from itertools import combinations as C, permutations as P
from functools import lru_cache
def require(b):
    if not b:raise ArithmeticError("balance check failed")
def iscycle(A,t):
    return all(sum(A[i][j]for j in t)==1 for i in t)
def tournament(n,h):
    A=[[0]*n for _ in range(n)]
    for i,j in C(range(n),2):
        A[i][j]=h%2;A[j][i]=1-h%2;h//=2
    return A
def code(A,x):
    return sum(A[i][j]<<k for k,(i,j) in enumerate(C(x,2)))
@lru_cache(None)
def reps(n):
    if n==2:return [0]
    found=set();V=range(n)
    for h in reps(n-1):
        for ext in range(1<<(n-1)):
            A=tournament(n-1,h)
            for i in range(n-1):A[i].append((ext>>i)&1)
            A.append([1-A[i][-1] for i in range(n-1)]+[0])
            ds=list(map(sum,A))
            if ds[-1]!=min(ds):continue
            found.add(min(code(A,p)for p in P(V) if all(ds[p[i]]<=ds[p[i+1]] for i in range(n-1))))
    return sorted(found)
def data(n):
    V=set(range(n))
    for h in reps(n):
        A=tournament(n,h)
        marks=set()
        for t in C(V,3):
            if not iscycle(A,t):continue
            d={u:sum(A[u][j]for j in t)for u in V.difference(t)}
            if {0,3}<=set(d.values()):break
            for u,val in d.items():
                if val in (0,3):marks.add(frozenset((*t,u)))
        else:
            if not marks:continue
            score={}
            for x in V:
                if not any(x not in e for e in marks):continue
                R=V-{x}
                for i in R:
                    f=min(code(A,(i,)+p) for p in P(R-{i}))
                    score[f]=score.get(f,0)+2*A[i][x]-1
            yield h,score,min(len(e&f)for e in marks for f in marks),len(marks)
def verify():
    import json
    from pathlib import Path
    W={int(k):x for k,x in json.loads(Path(__file__).with_name('balance.json').read_text()).items()}
    require(len(W)==75 and all(type(x)==int for x in W.values()))
    records=list(data(7)); require(len(reps(7))==456 and len(records)==106)
    slack=[]
    for h,score,cross,m in records:
        value=sum(x*W.get(k,0) for k,x in score.items())
        require(value>=0)
        if cross<3:
            require(value>=121405589760)
            slack.append(value)
    print("PASS 456 tournaments,",len(records),"marked without sandwich,",len(slack),"with separated marks, minimum weight",min(slack))
if __name__=='__main__':verify()
