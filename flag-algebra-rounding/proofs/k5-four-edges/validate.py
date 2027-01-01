"""Validate matrices directly from the integer certificate read by both C++ checks."""
from pathlib import Path
from itertools import combinations

def require(ok):
    if not ok: raise ArithmeticError('verification failed')

def psd(G,n):
    require(len(G)==n and all(len(r)==n for r in G))
    require(all(type(t)==int and t==G[j][i] for i,r in enumerate(G) for j,t in enumerate(r)))
    # Bareiss elimination on symmetric matrix, every zero diagonal must have zero row.
    M=[r[:] for r in G];last=1;rank=0
    for k in range(n):
        t=M[k][k]
        require(t>=0)
        if t==0:
            require(not any(M[k][k:]))
            continue
        rank+=1
        for i in range(k+1,n):
            for j in range(k+1,i+1):
                v,r=divmod(M[i][j]*t-M[i][k]*M[j][k],last)
                require(r==0)
                M[i][j]=M[j][i]=v
        last=t
    return rank

def words(n):
    # Extensions of root 0..n-1 by one vertex, all extensions satisfy evenness.
    W=list(combinations(range(n),4))+[t+(n,) for t in combinations(range(n),3)]; checks=[]
    for f in combinations(range(n+1),5):
        checks.append(sum(1<<W.index(e) for e in combinations(f,4)))
    d={a:[] for a in (0,3,15)}
    for code in range(1<<len(W)):
        r=code&31
        if r in d and all((code&c).bit_count()%2==0 for c in checks):d[r].append(code>>5)
    return d

P=Path(__file__).resolve().parent
T=iter(map(int,(P/'all.cert').read_bytes().split()))
D=next(T)
def matrix(n,m):
    return [[next(T) for _ in range(m)] for _ in range(n)]
Q=[matrix(n,n)for n in (2,16,64,64,64)]
h=next(T)
A=matrix(32,16)
B=matrix(1024,64)
require(next(T,None) is None)
require(D>0 and h>0)
require(h==10**6)
ranks=[psd(g,len(g)) for g in Q]
require(ranks[0]==1 and all(5*u+11*v==0 for u,v in Q[0]))
require(ranks==[1,12,63,63,57])
require(25600*Q[0][0][0]>3*121*D)
for C,W in [(A,[v for v in range(32) if v.bit_count()%2==0]),(B,words(5)[15])]:
    for i,w in enumerate(W):
        require(C[w]==[h*int(i==j) for j in range(len(W))])
print('PASS exact PSD ranks',ranks,'and unchanged odd-flag projections')
# Independent check of the lower construction on partitions and cross signs.
import itertools as it
from fractions import Fraction
def test():
    c={};p=Fraction()
    for mask in range(32):
        a=[i for i in range(5) if mask>>i&1];b=[i for i in range(5) if not mask>>i&1]
        n0=n4=0
        for word in it.product([1,-1],repeat=len(a)*len(b)):
            E=dict(zip(it.product(a,b),word));k=0
            for i in range(5):
                A=[j for j in a if i!=j];B=[j for j in b if i!=j]
                if len(A)==len(B)==2:
                    t=1
                    for e in it.product(A,B):t*=E[e]
                    k+=t<0
                else:k+=len(A)%2
            require(k in [0,2,4]);n4+=k==4;n0+=1
        q=Fraction(n4,n0)
        require(q==[0,1,Fraction(3,4)][min(len(a),len(b))])
        p+=q/32
    require(p==Fraction(25,32))
    print('PASS two-part sign construction',p)
test()
