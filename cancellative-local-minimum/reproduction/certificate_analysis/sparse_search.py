import gzip,json,itertools,sys,math,time
from pathlib import Path
from fractions import Fraction
from collections import Counter
import numpy as np
import sympy as sp
from scipy.sparse import coo_matrix,csc_matrix,hstack,vstack
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'cancellative_084'
sys.path.insert(0,str(SRC))
from verify import positions,Projection,relabellings
c=json.load(gzip.open(SRC/'n6-edge-fano.json.gz'))
lines={(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)}
weights=[2,2,2,1,1,1,1]

def fano_code(parts):
    mask=0
    for e,bit in positions(len(parts)).items():
        im=tuple(sorted(parts[i] for i in e))
        if (len(e)==2 and im[0]!=im[1]) or (len(e)==3 and im in lines):
            mask|=1<<bit
    return mask

def primitive(vec):
    ds=math.lcm(*(int(x.q) for x in vec))
    z=[int(x*ds) for x in vec]
    g=math.gcd(*z)
    z=[x//g for x in z]
    if next(x for x in z if x)!=abs(next(x for x in z if x)):
        z=[-x for x in z]
    return z

def setup():
    lookup={};off=0; offsets=[]; bases=[]
    for bi,b in enumerate(c['blocks']):
        k,r=b['size'],b['roots'];d=len(b['flags'])
        mp=lookup.setdefault(r,{})
        for i,code in enumerate(b['flags']):
            for remap in relabellings(k,r):mp[remap(code)]=(bi,i)
        offsets.append(off);off+=d*(d+1)//2
    for bi,b in enumerate(c['blocks']):
        k,r=b['size'],b['roots'];d=len(b['flags'])
        root=Projection(k,tuple(range(r)))(b['flags'][0])
        rows=set()
        for fixed in itertools.product(range(7),repeat=r):
            if fano_code(fixed)!=root:continue
            row=[0]*d
            for free in itertools.product(range(7),repeat=k-r):
                code=fano_code(fixed+free)
                bj,i=lookup[r][code]
                assert bj==bi
                row[i]+=math.prod(weights[j] for j in free)
            rows.add(tuple(row))
        V=sp.Matrix(sorted(rows)) if rows else sp.zeros(0,d)
        basis=[primitive(v) for v in V.nullspace()]
        bases.append(basis)
        print('basis',bi,d,'Fano rank',V.rank(),'free',len(basis),'support/max',
              sorted(Counter(sum(x!=0 for x in v) for v in basis).items()),max((abs(x) for v in basis for x in v),default=0),flush=True)
    hosts=c['hosts'];orbits=[]
    for g in hosts:orbits.append({p(g) for p in relabellings(6)})
    shmap={}
    for i,(g,q) in enumerate(c['shadow']):
        for p in relabellings(4):shmap[p(g)]=i
    emap={}
    for i,(g,q) in enumerate(c['edge']):
        for p in relabellings(3):emap[p(g)]=i
    projs=[]
    for r,mp in lookup.items():
        k=(6+r)//2
        projs.append((mp,Projection(6,tuple(range(k))),Projection(6,tuple(range(r))+tuple(range(k,6)))))
    pair_rest=Projection(6,(2,3,4,5));edge_rest=Projection(6,(3,4,5));edge_bit=1<<positions(6)[0,1,2]
    rr=[];cc=[];dd=[];sh=np.zeros((804,16));ed=np.zeros((804,5));bvec=np.zeros(804)
    for hi,orbit in enumerate(orbits):
        cnt=Counter();s=Counter();e=Counter();mean_e=0
        for g in orbit:
            for mp,left,right in projs:
                le=mp.get(left(g));ri=mp.get(right(g))
                if le is None or ri is None:continue
                bi,i=le;bj,j=ri
                if bi==bj:
                    if i>j:i,j=j,i
                    d=len(c['blocks'][bi]['flags'])
                    col=offsets[bi]+i*d-i*(i-1)//2+(j-i)
                    cnt[col]+=1
            s[shmap[pair_rest(g)]]+=25*(g&1)-21
            e[emap[edge_rest(g)]]+=25*bool(g&edge_bit)-3
            mean_e+=bool(g&edge_bit)
        l=len(orbit)
        for col,v in cnt.items():rr.append(hi);cc.append(col);dd.append(v/l)
        for j,v in s.items():sh[hi,j]=v/(25*l)
        for j,v in e.items():ed[hi,j]=v/(25*l)
        bvec[hi]=.12-mean_e/l
    M=coo_matrix((dd,(rr,cc)),shape=(804,off)).tocsc()
    from scipy.sparse import save_npz
    save_npz(HERE/'gram_counts.npz',M)
    np.savez(HERE/'linear_counts.npz',sh=sh,ed=ed,bvec=bvec)
    (HERE/'bases.json').write_text(json.dumps({'offsets':offsets,'bases':bases}))
    return M,sh,ed,bvec,offsets,bases

def load():
    from scipy.sparse import load_npz
    if not (HERE/'bases.json').exists():return setup()
    M=load_npz(HERE/'gram_counts.npz');r=np.load(HERE/'linear_counts.npz');b=json.loads((HERE/'bases.json').read_text())
    return M,r['sh'],r['ed'],r['bvec'],b['offsets'],b['bases']

def search(mode=1):
    M,sh,ed,bvec,offsets,bases=load()
    vr=[];vc=[];vd=[];vectors=[]
    for bi,basis in enumerate(bases):
        d=len(c['blocks'][bi]['flags'])
        chosen=set(tuple(v) for v in basis)
        if mode>=1:
            for u,v in itertools.combinations(basis,2):
                for sign in [-1,1]:
                    chosen.add(tuple(a+sign*b for a,b in zip(u,v)))
        for vec in sorted(chosen):
            if not min(vec)<0<max(vec):continue
            col=len(vectors);vectors.append((bi,vec))
            norm=max(abs(x) for x in vec)**2
            for i,a in enumerate(vec):
                if not a:continue
                for j in range(i,d):
                    if vec[j]:
                        vr.append(offsets[bi]+i*d-i*(i-1)//2+(j-i));vc.append(col);vd.append(a*vec[j]/norm)
    V=coo_matrix((vd,(vr,vc)),shape=(M.shape[1],len(vectors))).tocsc()
    Q=M@V
    A=hstack([Q,csc_matrix(sh),csc_matrix(ed),csc_matrix(-np.ones((804,1)))],format='csc')
    print('LP',A.shape,A.nnz,flush=True)
    obj=np.r_[np.zeros(Q.shape[1]+21),1]
    bounds=[(0,None)]*Q.shape[1]+[(None,None)]*16+[(0,None)]*5+[(None,None)]
    res=linprog(obj,A_ub=A,b_ub=bvec,bounds=bounds,method='highs',options={'dual_feasibility_tolerance':1e-8,'primal_feasibility_tolerance':1e-8,'time_limit':60})
    print(res.message,flush=True)
    if res.success:
        ix=np.flatnonzero(res.x[:Q.shape[1]]>1e-7)
        print('terms',len(ix),'objective',res.fun,'max error',max(A@res.x-bvec),flush=True)
        out={'gap':float(res.x[-1]),'terms':[(float(res.x[i]),vectors[i]) for i in ix], 'shadow':res.x[Q.shape[1]:Q.shape[1]+16].tolist(),'edge':res.x[-6:-1].tolist()}
        (HERE/f'sparse_solution_{mode}.json').write_text(json.dumps(out))
    return res

if __name__=='__main__':search(int(sys.argv[1]) if len(sys.argv)>1 else 1)
