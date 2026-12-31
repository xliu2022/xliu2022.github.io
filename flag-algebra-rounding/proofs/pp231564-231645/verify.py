"""Pure Python verification of two quadratic-field flag certificates.
No floating point, external algebra packages, IPM output, or precomputed flag tables."""
from itertools import permutations as perms, combinations as choose
from functools import lru_cache
from math import comb,factorial,isqrt,lcm
from pathlib import Path
import gzip,json
if not __debug__:raise SystemExit('assertions required')
def mat(data,m):
    d,rows=data
    assert isinstance(d,int) and d>0
    out=[]
    for row in rows:
        v={}
        for j,a,b in row:
            assert all(type(x)==int for x in (j,a,b)) and 0<=j<m and j not in v
            v[j]=a,b
        out.append(v)
    return d,out
def verify_spd(d,rows):
    # Integer approximation. Entrywise error < 2 in units of 2^-40.
    m=len(rows);a=[[rows[i].get(j,(0,0)) for j in range(m)]for i in range(m)]
    assert a==list(map(list,zip(*a)))
    bits=max(abs(v).bit_length() for r in a for u,v in r)+43
    r=isqrt(3<<(2*bits))
    h=[[(((x<<bits)+y*r)<<40)//(d<<bits) for x,y in row]for row in a]
    for i in range(m):h[i][i]-=2*m+(((1<<40)+249)//250)
    last=1
    for k in range(m):
        curr=h[k][k]
        assert curr>0
        for i in range(k+1,m):
            for j in range(i,m):
                h[i][j],rem=divmod(h[i][j]*curr-h[k][i]*h[k][j],last)
                assert not rem
        last=curr
def scale(K,Y):
    d,y=mat(Y,len(Y[1]));s,x=mat(K,len(y))
    verify_spd(d,y)
    # Full congruence with integer pairs representing numerators in Z[sqrt(3)].
    n=len(x)
    A=[]
    for a in x:
        line=[]
        for b in x:
            r=t=0
            for i,(u,v) in a.items():
                for j,(p,q) in b.items():
                    g,h=y[i].get(j,(0,0))
                    w=u*p+3*v*q;z=u*q+v*p
                    r+=w*g+3*z*h;t+=w*h+z*g
            line.append((r,t))
        A.append(line)
    assert A==list(map(list,zip(*A)))
    return d*s*s,A
def positive(a,b):
    if not b:return a>0
    if b>0:return a>=0 or 3*b*b>a*a
    return a>0 and a*a>3*b*b
def rank(v):
    s=sorted(v)
    return tuple(s.index(x) for x in v)
@lru_cache(None)
def orders(k):return list(perms(range(k)))
def flags(k):
    n=(6+k)//2
    ind=[{} for _ in orders(k)]
    for mark in choose(range(n),k):
        for p in orders(n):
            t=orders(k).index(rank([p[i] for i in mark]))
            ind[t][mark,p]=len(ind[t])
    assert all(len(d)==comb(n,k)*factorial(n)//factorial(k) for d in ind)
    return ind
def good(s):
    def inside(u):
        return not any(x<z<y or y<x<z for x,y,z in choose(u,3))
    return any(tuple(sorted(s[:i]))==tuple(range(i)) and inside(s[:i]) and inside(s[i:])for i in range(7))
def check(pi):
    with gzip.open(Path(__file__).with_name('cert')/(pi+'.json.gz'),'rt')as f:o=json.load(f)
    assert o['pattern']==pi and pi in ('231564','231645')
    target=tuple(int(t)-1 for t in pi)
    F={k:flags(k)for k in (0,2,4)}
    Q={};D=16
    for k,b,K,Y in o['blocks']:
        assert (k,b)not in Q
        d,q=scale(K,Y)
        assert len(q)==len(F[k][b])
        d*=comb(6,k)*comb(6-k,(6-k)//2)
        Q[k,b]=d,q
        D=lcm(D,d)
    assert set(Q)=={(k,b)for k in F for b in range(factorial(k))}
    yes=no=0;cnt=0
    for p in orders(6):
        a,b=105*(D//16)-int(p==target)*D,-60*(D//16)
        for k in F:
            for r in choose(range(6),k):
                t=orders(k).index(rank([p[i]for i in r]))
                d,gram=Q[k,t]
                u=[j for j in range(6)if j not in r]
                def col(z):
                    seq=sorted(r+tuple(z))
                    return F[k][t][tuple(seq.index(i)for i in r),rank([p[i]for i in seq])]
                for s in choose(u,(6-k)//2):
                    i=col(s)
                    j=col(x for x in u if x not in s)
                    x,y=gram[i][j]
                    a-=x*(D//d);b-=y*(D//d);cnt+=1
        if good(p):
            assert a==b==0,(p,a,b)
            yes+=1
        else:
            assert positive(100*a-3*D,100*b),p
            no+=1
    assert (yes,no,cnt)==(107,613,100800)
    print('PASS',pi,'27 PSD matrices (middle > 0.004 I),',cnt,'ordered products,',yes,'exact tight rows,',no,'slacks > 3/100')
if __name__=='__main__':
    for pi in ('231564','231645'):check(pi)
