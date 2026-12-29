import sys
from rootLP import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'weighted'/'sdp'))
import meta 
def compute_map(c):
    A=c['code'];n=len(A)
    dim=0;metaRows=list(meta.local());parts=[]
    for b in metaRows:
        b['offset']=dim
        dim+=b['n']**2
    for t in (1,3,5):
        B=[b for b in metaRows if b['t']==t]
        k=(t-1);a=(7-t)//2
        m=(1<<(t*(t-1)//2))
        f=np.array(B[0]['flag']);nflag=B[0]['n']
        lookup=np.full(m,-1,'i4')
        for b in B:lookup[b['root']]=b['offset']
        norm=np.zeros(dim,dtype='i8')
        for b in B:
            aut=sum(sub(b['root'],(0,*p))==b['root'] for p in permutations(range(1,t)))
            v=720//(meta.comb(6,k)*meta.comb(6-k,a)*aut)
            norm[b['offset']:b['offset']+nflag*nflag]=v
        q=[]
        for p in permutations(range(6),k):
            S=[j for j in range(6)if j not in p]
            roots=(6,)+p
            v=lookup[sub(A,roots)]
            for w in combinations(S,a):
                l=f[sub(A,roots+w)//m]
                r=f[sub(A,roots+tuple(i for i in S if i not in w))//m]
                q.append(np.where(v<0,-1,v+l*nflag+r))
        q=np.stack(q,axis=1)
        count=(q>=0).sum(axis=1)
        assert np.min(count)>0
        i,j=np.where(q>=0)
        parts.append(sparse.csr_matrix((norm[q[i,j]],(i,q[i,j])),(n,dim)))
        print(t,len(B),nflag,parts[-1].nnz,flush=True)
        assert (parts[-1].sum(1)==720).all()
    return sum(parts)
