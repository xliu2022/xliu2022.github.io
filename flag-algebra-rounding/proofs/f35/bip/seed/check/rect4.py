"""The asymmetric 4 by 4 certificate. No graph or scientific libraries needed."""
from itertools import permutations
from fractions import Fraction as F
import sys
def ints(f):
    for line in open(f):
        yield from map(int,line.split())
def run(fn,tn):
    w=ints(fn)
    den,m,k,d=[next(w)for _ in range(4)]
    assert (den,m,k,d)==(2**42,1,317,56)
    reps=[next(w)for _ in range(k)]
    assert [next(w)for _ in range(6)]==[0]*6
    grams=[]
    for _ in range(d):
        n,r=next(w),next(w)
        assert 0<=r<=n<=100
        V=[[next(w)for _ in range(r)] for _ in range(n)]
        grams.append([[sum(a*b for a,b in zip(u,v))for u in V]for v in V])
    assert next(w,None) is None
    t=ints(tn)
    funcs=[]
    for _ in range(8):
        r,c,n=next(t),next(t),next(t)
        assert r in (0,2,4) and c in (0,2,4) and r+c<8
        a,b=2+r//2,2+c//2
        assert n==1<<(a*b)
        tab=[]
        def select(x,pos):
            return sum(((x>>i)&1)<<j for j,i in enumerate(pos))
        root=[b*i+j for i in range(r)for j in range(c)]
        seen={}
        for z in range(n):
            h,v=next(t),next(t)
            assert 0<=h<len(grams) and 0<=v<len(grams[h])
            u=select(z,root)
            assert seen.setdefault(u,h)==h
            tab.append((h,v))
        def sub(l,r):
            ids=[4*i+j for i in l for j in r]
            low=[sum(((x>>i)&1)<<j for j,i in enumerate(ids) if i<8) for x in range(256)]
            high=[sum(((x>>(i-8))&1)<<j for j,i in enumerate(ids) if i>=8) for x in range(256)]
            return [tab[low[g&255]|high[g>>8]]for g in range(65536)]
        A=sub(range(a),range(b))
        B=sub([*range(r),*range(a,4)],[*range(c),*range(b,4)])
        funcs.append([grams[j][x][y] for (j,x),(l,y)in zip(A,B)])
    assert next(t,None) is None
    def value(g):
        a=sum((g>>(4*i))%2<<i for i in range(4))
        b=sum((g>>(4*i+1))%2<<i for i in range(4))
        key=a!=b and a.bit_count()==b.bit_count()==3
        return (15*den**2 if key else 0)+32*sum(z[g]for z in funcs)
    v=list(map(value,range(65536)))
    checked=bytearray(65536)
    order=list(permutations(range(4)))
    best=0
    for x in reps:
        assert 0<=x<65536 and not checked[x]
        total=0
        for q in order:
            rows=[sum(((x>>(4*i+j))&1)<<l for l,j in enumerate(q))for i in range(4)]
            for i,j,k,l in order:
                y=rows[i]+16*rows[j]+256*rows[k]+4096*rows[l]
                checked[y]=1
                total+=v[y]
        best=max(best,total)
    assert all(checked)
    ans=F(best,32*576*den**2)
    print('all 65536 matrices covered, 2Q <=',ans,float(ans))
    assert ans<F('.0668124')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run(*sys.argv[1:])
