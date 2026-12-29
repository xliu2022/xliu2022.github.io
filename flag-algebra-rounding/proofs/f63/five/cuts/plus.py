from products import *
def extras(c):
    A=c['code'];M=len(A);idx=np.arange(M)
    F=np.zeros(1<<15,'i8');F[[mask(p) for p in permutations(range(6))]]=1
    pf=np.zeros((M,8),'i8')
    u=np.zeros(M,'i8');v=np.zeros(M,'i8')
    for i,j in permutations(range(6),2):
        m=sub(A,(i,j,*(t for t in range(6) if t!=i and t!=j)))
        cat=sub(A,(i,j,6))
        pf[idx,cat]+=F[m]-F[m^1]
        u+=(cat==6)+(cat==7)
        v+=((cat==6)|(cat==7))*F[m]
    alt=np.zeros((M,2,16),'i8')
    for y in range(6):
        T=tuple(t for t in range(6) if t!=y)
        a=(A&bit(y,6)>0).astype('i8')
        q=[(A&bit(x,6)>0).astype('i8')+2*(A&bit(x,y)>0).astype('i8') for x in T]
        for j in range(16):
            m=sub(A,T)+sum(((j>>zz)&1)<<(10+t) for t,zz in enumerate(q))
            alt[idx,a,j]+=F[m]
    return dict(pf=pf,both=u,score=v,alt=alt)
base=rows
def rows(c,lo,hi,l=L,r=U):
    yield from base(c,lo,hi,l,r)
    for j in (0,1):
        z=c['rF'][:,j]-c['f'][:,j]
        yield 'equal',z,Q(0),0,0
        yield 'equal',-z,Q(0),0,0
        for k in range(16):
            if k in [10,12] or not c['alt'][:,j,k].any():continue
            yield 'alt',c['f'][:,j]-c['alt'][:,j,k],Q(0),0,0
    for j in range(8):
        yield 'other',c['pf'][:,j],Q(0),0,0
    yield 'hess',-c['score'],r,c['both'],0
