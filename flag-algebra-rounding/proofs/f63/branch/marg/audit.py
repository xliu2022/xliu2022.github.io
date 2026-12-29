"""Second count of scalar rows by relabelling only designated subsets."""
from amplify import cross
from data import *

def graph(A,S):
    return sum(A[:,a,b]<<k for k,(a,b) in enumerate((a,b) for j,b in enumerate(S)for a in S[:j]))
def type_table(n,fix=0):
    G=np.arange(1<<comb(n,2),dtype='i8')
    A=np.zeros((len(G),n,n),dtype='i8')
    for k,(a,b) in enumerate((a,b) for b in range(n)for a in range(b)):A[:,a,b]=A[:,b,a]=G>>k&1
    label=G.copy()
    for p in permutations(range(fix,n)):label=np.minimum(label,graph(A,tuple(range(fix))+p))
    return np.unique(label,return_inverse=True)[1].ravel()
def target():
    good=np.zeros(32768,'i8')
    # One terminal leaf, its degree-two parent, a diamond joined at a high vertex.
    for g in range(32768):
        if g.bit_count()!=7:continue
        nbr=[set()for _ in range(6)]
        for k,(a,b)in enumerate((a,b)for b in range(6)for a in range(b)):
            if g>>k&1:nbr[a].add(b);nbr[b].add(a)
        if sorted(map(len,nbr))!=[1,2,2,2,3,4]:continue
        v=next(i for i in range(6)if len(nbr[i])==1)
        w=next(iter(nbr[v]))
        if len(nbr[w])==2 and len(nbr[next(iter(nbr[w]-{v}))])==4:good[g]=1
    assert sum(good)==360
    return good

def census():
    G=np.loadtxt(base/'hosts.txt',dtype='i8')
    A=np.zeros((len(G),7,7),dtype='i8')
    for k,(a,b) in enumerate((a,b) for b in range(7)for a in range(b)):A[:,a,b]=A[:,b,a]=G>>k&1
    Y=ordered(G);d=indicators(Y);d.update(extra(Y))
    B,V=payload(Y)
    slots=np.arange(len(A))
    F=target();degree=type_table(6,1)
    h3=np.array([a.bit_count()for a in range(8)])
    c4=type_table(4);c5=type_table(5)
    m=np.zeros((len(A),544),dtype='i8');h=np.zeros_like(m)
    v=np.zeros_like(V);r=np.zeros((len(A),6),dtype='i8')
    f=np.zeros(len(A),'i8');a=f.copy()
    t=np.zeros((4,len(A),11),'i8');s=np.zeros((4,len(A),4),'i8');q=np.zeros((2,len(A),34),'i8')
    for i in range(7):
        U=[j for j in range(7)if j!=i]
        tg=F[graph(A,U)]
        f+=tg*720;a+=tg*A[:,i].sum(1)*120
        for j in U:
            x=degree[graph(A,[j]+[k for k in U if k!=j])]
            m[slots,x]+=120;h[slots,x]+=120*A[:,i,j]
        for j,k in combinations(U,2):
            u=3*A[:,j,k]+A[:,i,j]+A[:,i,k]
            tg1=F[graph(A,[j,k]+[w for w in U if w!=j and w!=k])^1]
            r[slots,u]+=48*(tg-tg1)
    for i,j in combinations(range(7),2):
        v[:,0]+=240*A[:,i,j]
        q[A[:,i,j],slots,c5[graph(A,[k for k in range(7)if k!=i and k!=j])]]+=240
    for S in combinations(range(7),3):
        u=h3[graph(A,S)];v[:,1]+=144*(u==2);v[:,2]+=144*(u==3)
        T=[i for i in range(7)if i not in S]
        t[u,slots,c4[graph(A,T)]]+=144
        for T1 in combinations(T,3):s[u,slots,h3[graph(A,T1)]]+=36
    assert np.array_equal(v,V)
    assert np.array_equal(m,d['M0']) and np.array_equal(h,d['M1'])
    assert np.array_equal(f,d['f']) and np.array_equal(a,d['a']) and np.array_equal(f-a,d['aa'])
    assert all(np.array_equal(r[:,i],d['r'+str(i)])for i in range(6))
    assert all(np.array_equal(x,y) for x,y in zip(cross(Y),[t,s,q]))
    print('Second count matches all objective, root, pair, degree and independence rows')
if __name__=='__main__':census()
