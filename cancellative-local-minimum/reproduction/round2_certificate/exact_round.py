"""Rational rounding and exact tight-host projection for reduced certificates."""
import sys,json,gzip,math,csv,itertools
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import scipy.linalg as la
import sympy as sp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'certificate_analysis'))
import sparse_search as old
c=old.c

def main():
    name=sys.argv[1] if len(sys.argv)>1 else 'active13_interior'
    d=json.load(open(HERE/(name+'.json')))
    M,sh,ed,bvec,offsets,bases=old.load()
    K=np.rint(M.toarray()*18000).astype(np.int64)
    SH=np.rint(sh*18000).astype(np.int64)
    ED=np.rint(ed*18000).astype(np.int64)
    BV=np.rint(bvec*18000).astype(np.int64)
    good=np.array([int(r['host_index']) for r in csv.DictReader(open(old.SRC/'tight-six.csv'))])
    blocks={}
    den=10**14
    def rnd(x):return F(round(float(x)*den),den)
    for bi,q in zip(d['labels'],d['Q']):
        if bi>=0:
            B=np.array(bases[bi],dtype=np.int64).T
            meta=c['blocks'][bi].copy()
            width=len(meta['flags'])*(len(meta['flags'])+1)//2
            KK=K[:,offsets[bi]:offsets[bi]+width]
        else:
            assert bi<=-100
            root=-100-bi
            z=np.load(HERE/f'root3_{root}.npz')
            B=np.rint(z['basis']).astype(np.int64)
            KK=np.rint(z['M']*18000).astype(np.int64)
            meta={'roots':3,'size':4,'flags':[int(x) for x in z['flags']]}
        P=np.linalg.pinv(B)
        R=P@np.array(q)@P.T
        R=(R+R.T)/2
        RR=np.array([[rnd(x) for x in row] for row in R],dtype=object)
        blocks[bi]={'B':B,'R':RR,'K':KK,'meta':meta}
    aa=np.array([rnd(x) for x in d['a']],dtype=object)
    bb=np.array([rnd(max(0,x)) for x in d['b']],dtype=object)
    # Leave genuinely positive multipliers free; keep numerical zero slots fixed.
    for j in range(5):
        if d['b'][j]<1e-8:bb[j]=F(0)
    def gram(b):
        B=b['B'].astype(object)
        return B@b['R']@B.T
    def flatten(Q):
        return np.array([Q[i,j] for i in range(len(Q)) for j in range(i,len(Q))],dtype=object)
    def coefficients():
        vals=SH.astype(object)@aa+ED.astype(object)@bb-BV.astype(object)
        for bi,b in blocks.items():
            v=flatten(gram(b))
            vals+=b['K'].astype(object)@v
        return vals
    vals=coefficients()
    print('initial good excess',max(abs(float(vals[i]))/18000 for i in good),flush=True)
    columns=[];identities=[]
    supports={0:{0,10,22,23,26},1:{4,5,21,22,23,24,30,31,32,33,34,35,36}}
    for bi in [0,1]:
        B=blocks[bi]['B'];n=B.shape[0]
        ids=[j for j in range(B.shape[1]) if set(np.flatnonzero(B[:,j]))<=supports[bi]]
        print('good kernel coords',bi,ids,flush=True)
        for ii,i in enumerate(ids):
            for j in ids[ii:]:
                Q=np.outer(B[:,i],B[:,j])
                if i!=j:Q+=Q.T
                v=np.array([Q[k,l] for k in range(n) for l in range(k,n)],dtype=np.int64)
                col=blocks[bi]['K'][good]@v
                columns.append(col);identities.append(('R',bi,i,j))
    for j in range(16):columns.append(SH[good,j]);identities.append(('a',j))
    for j in range(5):
        if bb[j]>0:columns.append(ED[good,j]);identities.append(('b',j))
    W=np.array(columns,dtype=np.int64).T
    rank=np.linalg.matrix_rank(W.astype(float))
    norms=np.linalg.norm(W.astype(float),axis=0);norms[norms==0]=1
    _,_,piv=la.qr(W/norms,pivoting=True,mode='economic')
    chosen=piv[:rank]
    _,_,rows=la.qr(W[:,chosen].T.astype(float),pivoting=True,mode='economic')
    rows=rows[:rank]
    WS=sp.Matrix(W[np.ix_(rows,chosen)].tolist())
    rhs=sp.Matrix([-sp.Rational(vals[good[i]].numerator,vals[good[i]].denominator) for i in rows])
    delta=WS.inv()*rhs
    print('tight equations rank',rank,'max scaled correction',max(float(abs(z))*norms[j] for j,z in zip(chosen,delta)),flush=True)
    for j,z in zip(chosen,delta):
        q=F(int(z.p),int(z.q));ident=identities[j]
        if ident[0]=='R':
            _,bi,a,b=ident
            blocks[bi]['R'][a,b]+=q
            if a!=b:blocks[bi]['R'][b,a]+=q
        elif ident[0]=='a':aa[ident[1]]+=q
        else:bb[ident[1]]+=q
    vals=coefficients()
    assert all(vals[i]==0 for i in good),'tight projection failed'
    worst=max(vals);bad=[i for i in range(804) if i not in good]
    min_slack=-max(vals[i] for i in bad)/18000
    print('max excess',float(worst)/18000,'min bad slack',float(min_slack),flush=True)
    if worst>0:raise ValueError('Coefficient verification failed')
    out={'version':1,'order':6,'x':'21/25','y':'3/25','hosts':c['hosts'],
         'shadow':[[g,str(q)] for (g,_),q in zip(c['shadow'],aa)],
         'edge':[[g,str(q)] for (g,_),q in zip(c['edge'],bb)],'blocks':[]}
    assert all(q>=0 for q in bb)
    from verify import check_psd
    for bi,b in blocks.items():
        Q=gram(b);common=math.lcm(*(q.denominator for q in Q.flat))
        ints=[[q.numerator*(common//q.denominator) for q in row] for row in Q]
        rank=check_psd(ints)
        block=b['meta'].copy();block['gram']=[str(q) for q in flatten(Q)]
        out['blocks'].append(block)
        print('exact PSD',bi,rank,flush=True)
    dest=HERE/(name+'-exact.json.gz')
    dest.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
    bmax=max(bb)
    data={'retained_labels':list(blocks),'min_bad_slack':str(min_slack),
          'max_B_coefficient':str(bmax),'defect_constant':str(min_slack/(1+bmax)),
          'slack_ge_1_over_5000':bool(min_slack>=F(1,5000)),
          'Bmax_le_224':bool(bmax<=224),
          'defect_constant_ge_1_over_1125000':bool(min_slack/(1+bmax)>=F(1,1125000))}
    (HERE/(name+'-exact-metadata.json')).write_text(json.dumps(data,indent=2))
    print('quantitative checks',data['slack_ge_1_over_5000'],data['Bmax_le_224'],
          data['defect_constant_ge_1_over_1125000'],flush=True)
    print('saved',dest,flush=True)

if __name__=='__main__':main()
