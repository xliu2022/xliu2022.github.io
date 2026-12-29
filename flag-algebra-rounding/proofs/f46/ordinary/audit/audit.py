"""Independent flag products, exact tests for the F46 eight-vertex witness."""
from common import *

from multiprocessing import get_context
import seeds
# Audit every typed flag, following the F30 order-eight auditor.
def bit(i,j):
    a,b=sorted((i,j));return 1 << (b*(b-1)//2+a)
def edges(t):
    return [(i,j)for j in range(t)for i in range(j)]
def audit_types():
    seen={t:set()for t in (0,2,4,6)}
    for b in BLOCKS:
        t=b['t'];m=(8+t)//2;root=b['root'];f=b['flag']
        codes={sum(bit(p[i],p[j])for i,j in edges(t) if root&bit(i,j)) for p in permutations(range(t))}
        assert codes.isdisjoint(seen[t]);seen[t].update(codes)
        fixed=[(i,j)for i,j in edges(m) if j>=t]
        assert len(f)==1<<len(fixed)
        used=set();pending=set(range(len(f)))
        while pending:
            x=min(pending);im=set()
            for q in permutations(range(t,m)):
                p=tuple(range(t))+q
                im.add(sum(bit(p[i],p[j])for k,(i,j) in enumerate(fixed) if x>>k&1) >> comb(t,2))
            assert im<=pending and len({f[y]for y in im})==1 and f[x] not in used
            used.add(f[x]);pending-=im
        assert used==set(range(b['n']))
    assert all(len(s)==1<<comb(t,2)for t,s in seen.items())
    print('All types and tail orbits verified.')
def products(tmp):
    data=np.fromfile(tmp/'counts','u4')
    pos=0;out=[]
    for i in range(12346):
        m=int(data[pos]);pos+=1
        row=data[pos:pos+2*m].reshape(m,2)
        assert np.all(row[:-1,0]<row[1:,0]) and min(row[:,1])>0 and max(row[:,1])<=40320
        pos+=2*m
        out.append(row)
    assert len(data)==pos
    literal=np.fromfile(tmp/'full','u4')
    opt=np.load(tmp/'role.npy')
    index=0
    for j,row in enumerate(out):
        n,c=map(int,literal[index:index+2]);index+=2
        assert n==len(row) and 6*c==sum(opt[j,:6])
        b=literal[index:index+2*n].reshape(n,2);index+=2*n
        assert np.array_equal(b[np.argsort(b[:,0])],row)
    assert index==len(literal)
    print('All products and all target counts match literal permutations.')
    return out
