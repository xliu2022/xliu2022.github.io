"""Seven iid draws. Independent of the solver and of previous flag tables."""
from pathlib import Path
from itertools import permutations,combinations
from math import comb,factorial
from fractions import Fraction as Q
import numpy as np
if not __debug__:raise RuntimeError("assertions required")
n=1<<40
def bit(a,b):
 i,j=sorted((a,b));assert i<j
 return 1<<(j*(j-1)//2+i)
def image(g,p):
 return sum((((g&bit(p[i],p[j]))!=0)*bit(i,j)) for j in range(len(p)) for i in range(j))
def rank(n,t):
 m=comb(t,2)
 v=np.arange(1<<(comb(n,2)-m),dtype='i8')<<m
 key=np.minimum.reduce([image(v,tuple(range(t))+p) for p in permutations(range(t,n))])
 a,b=np.unique(key,return_inverse=True)
 return b.reshape(-1),len(a)
def ordered(hosts):
 assert len(hosts)==1044 and min(hosts)>=0 and max(hosts)<1<<21
 Y=np.empty((5040,len(hosts)),dtype='i4')
 for j,p in enumerate(permutations(range(7))):Y[j]=image(hosts,p)
 assert len(set(map(int,Y.min(0))))==1044
 assert min(np.bincount(Y.ravel(),minlength=1<<21))>0
 return Y
def sum_signed(index,vec):
 lower=min(vec);vec=vec-lower
 z=np.zeros(index.shape[1],object)
 width=40;scale=1<<width;shift=0
 while any(vec):
    z+=np.array(vec%scale,dtype='i8')[index].sum(axis=0).astype(object)*(1<<shift)
    vec=vec//scale;shift+=width
 return z+lower*len(index)
def count_seed(hosts):
 V=list(combinations(range(6),3))
 T=np.array([[len(set(i)&set(j))==2 for j in V]for i in V])
 def get(c):
    d={}
    for i in range(20):
        u=sum(int(T[i,x])<<j for j,x in enumerate(c))
        d[u]=i
        if i in c:d[u+(1<<c.index(i))]=i
    assert len(d)==25
    return d
 obs=[c for c in combinations(range(20),5) if all(sum(T[i,x] for i in c)==2 for x in c)]
 c=next(p for p in permutations(obs[0]) if all(T[p[i-1],p[i]] for i in range(5)))
 d=get(c)
 for i in range(5):
    for j in (-1,1):
        r=get([c[(i+j*l)%5]for l in range(5)])
        assert set(r)==set(d)
        assert all((d[a]==d[b])==(r[a]==r[b]) and T[d[a],d[b]]==T[r[a],r[b]] for a,b in combinations(d,2))
 print('pentagons in Johnson template',len(obs),'words',len(d))
 C=np.zeros((4,len(hosts)),dtype='i8')
 for ix,g in enumerate(map(int,hosts)):
    def adj(i,j):return not g&bit(i,j)
    for a,b in combinations(range(7),2):
        s=[x for x in range(7) if x not in (a,b)]
        E={i:[j for j in s if j!=i and adj(i,j)] for i in s}
        if not all(len(E[i])==2 for i in s):continue
        v=[s[0],E[s[0]][0]]
        while len(v)<5:v.append(next(k for k in E[v[-1]] if k!=v[-2]))
        assert len(set(v))==5 and adj(v[0],v[-1])
        i,j=(d.get(sum(int(adj(y,x))<<u for u,x in enumerate(v)),-1) for y in (a,b))
        C[0,ix]+=1;C[1,ix]+=int(min(i,j)>=0 and i!=j and T[i,j]!=adj(a,b))
        C[2,ix]+=int(i<0)+int(j<0)
        if min(i,j)>=0:C[3,ix]+=20*int(i==j)-1
 return C
def psd(data,Y):
 scores=np.zeros(Y.shape[1],object)
 j=0
 for t in (1,3,5):
    b=comb(t,2);m=(7+t)//2
    flags,size=rank(m,t)
    sel=[bit(i,k) for k in range(m,7) for i in range(k) if i<t or i>=m]
    assert len(sel)==comb(m,2)-b
    rows=Y&((1<<b)-1)
    left=flags[(Y>>b)&(len(flags)-1)]
    right=flags[sum(((Y&v)!=0).astype('i4')<<i for i,v in enumerate(sel))]
    lookup=np.zeros(1<<b,int)
    vals=[0]
    for base in range(1<<b):
        if min(image(base,p) for p in permutations(range(t)))!=base:continue
        au=sum(image(base,(0,)+p)==base for p in permutations(range(1,t)))
        k=factorial(t-1)//au
        assert k*au==factorial(t-1)
        U=data['U'+str(j)]
        assert U.shape==(size,size) and U.dtype==np.int64
        U=U.astype(object);Q0=U@U.T
        lookup[base]=len(vals)
        vals.extend((k*Q0).ravel().tolist())
        j+=1
    idx=lookup[rows];idx+=(idx>0)*(size*left+right)
    scores+=sum_signed(idx,np.array(vals,object))
 assert j==39
 return scores
def audit():
 data=np.load(Path(__file__).with_name('seed.npz'),allow_pickle=False)
 hosts=data['hosts']
 assert hosts.dtype==np.int64
 Y=ordered(hosts)
 print('orders',Y.size,'full labelled coverage',1<<21)
 C,E,R,S=count_seed(hosts)
 H=np.zeros(1<<10,'i8');G=np.zeros(1<<15,'i8')
 for p in permutations(range(5)):
    H[1023^sum(bit(i,j)for i,j in zip(p,p[1:]))]=1
 for p in permutations(range(6)):
    G[sum(bit(p[i],p[j]) for i,j in combinations(range(5),2) if j-i>1)]=1
 assert sum(G)==360 and sum(H)==60
 H=H[Y&1023].sum(0);G=G[Y&32767].sum(0)
 U,num=rank(6,1);assert num==544
 m=data['co'];assert m.dtype==np.int64 and m.shape==(545,) and min(m)>=0
 m=m.astype(object)
 degree=sum_signed(U[Y&32767]+544*((Y>>15)&1),np.r_[-3*m[1:],7*m[1:]])
 gram=psd(data,Y)
 assert all(type(x)==int for x in gram) and all(type(x)==int for x in degree)
 h=Q(720,7619);g=Q(197523360,24380792381);c=Q('1.069')
 result=[]
 for i in range(1044):
    v=(Q(int(E[i]))+Q('.14')*int(R[i])+Q('.054')*int(S[i])-Q('.000170')*int(C[i]))/21
    r=Q(int(G[i]),5040)-g+c*(Q(int(H[i]),5040)-h)
    result.append(v+Q(m[0],n)*r+Q(degree[i],10*5040*n)+Q(gram[i],5040*n*n))
 mx=max(result)
 print('max',mx,float(mx),'index',result.index(mx),'coefficient',Q(m[0],n))
 assert m[0]==690804310147 and mx==Q(-6451212340601808465952470913,13263556235424539102467494180500275200)
 assert mx<Q('-4e-10')
 print('C5 SEED PASS')
if __name__=='__main__':audit()
