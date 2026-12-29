from extra import *
import gzip,json
if not __debug__:raise RuntimeError('Assertions required')
def check(file,kind):
    with gzip.open(file,'rt') as f:L,pen,D,C,items=json.load(f)
    assert kind in (1,2)
    L=Q(L);pen=Q(pen)
    print(file,L,pen)
    label,b,names=problem(L,pen if kind==1 else Q(0))
    if kind!=1:
        G=group()
        func=ext2
        b=[func(t,L,pen)*len({tuple(sorted(g[i] for i in t)) for g in G}) for t in names]
    b=[z*D for z in b]
    assert len(items)==4 and D>0 and C>0
    for A,(off,low) in zip(label,items):
        n=len(A);M=[[0]*n for i in range(n)]
        for i in range(n):
            for j in range(i):M[i][j]=M[j][i]=off[i*(i-1)//2+j]
        for i in range(n):
            M[i][i]=-sum(M[i])
            for j in range(n):b[A[i][j]]-=M[i][j]
        k=n-1
        v=[low[i*(i+1)//2:(i+1)*(i+2)//2] for i in range(k)]
        vals=[0]*k
        for i in range(k):
            for j in range(i+1):
                z=M[i][j]*C*C-D*sum(x*y for x,y in zip(v[i],v[j]))
                if i==j:vals[i]+=z
                else:vals[i]-=abs(z);vals[j]-=abs(z)
        print('margin',min(vals));assert min(vals)>0
    assert not any(b)
    print(file,'PASS')
    return L,pen
if __name__=='__main__':assert check('joint.gz',1)==(Q('1.1'),Q('.00001'))
if __name__=='__main__':assert check('seven.gz',2)==(Q('.7'),Q('.6'))
