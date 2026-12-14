"""Exact arithmetic in Z[sqrt(10)]. All pairs are (constant, coefficient of sqrt(10))."""
from pathlib import Path
import hashlib,json,os,subprocess
import numpy as np
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'six'
def ge(a,b):
    return (a>=0 and (b>=0 or a*a>=10*b*b)) or (b>0 and 10*b*b>=a*a)
def readmeta():
    m=json.loads((DATA/'certificate.json').read_text())
    assert m['target']=='(-56+20*sqrt(10))/75'
    return m
def gramdata(meta,blocks):
    z=np.load(DATA/'factors.npz',allow_pickle=False)
    delta=int(meta['correction_denominator'])
    J=int(meta['scale']);K=1<<(2*int(meta['factor_bits']))
    ids=meta['indices']
    assert len(set(ids))==len(ids) and all(0<=k<len(blocks) for k in ids)
    assert delta>0 and J>0 and K>0
    assert all(k in ids for k,i,j,r,s in meta['corrections'])
    assert len(meta['reserves'])==len(blocks)
    pieces=[[],[]]
    for k,bl in enumerate(blocks):
        n=bl['n']
        if k not in ids:
            for v in pieces:v.append(np.zeros(n*(n+1)//2,dtype=object))
            continue
        args=[z[c+str(k)] for c in 'PQL']
        assert all(a.dtype.kind=='i' for a in args)
        P,Q,L=[a.astype(object) for a in args]
        d=P.shape[1]
        assert P.shape[0]==n and P.shape==Q.shape and L.shape==(d,d)
        # The remaining symmetric matrix is strictly diagonally dominant.
        U=np.eye(d,dtype=object)*(delta*int(meta['reserves'][k]))
        V=np.zeros((d,d),dtype=object)
        for h,i,j,a,b in meta['corrections']:
            if k!=h:continue
            assert 0<=i<=j<d
            for R,c in [(U,a),(V,b)]:
                R[i,j]+=int(c)
                if i!=j:R[j,i]+=int(c)
        for i in range(d):
            a=int(U[i,i]);b=int(V[i,i])
            for j in range(d):
                if i!=j and (U[i,j] or V[i,j]):
                    c=int(U[i,j]);f=int(V[i,j])
                    sign=1 if ge(c,f) else -1
                    a-=sign*c;b-=sign*f
            assert (a or b) and ge(a,b)
        U+=delta*(L@L.T)
        if not Q.any() and not V.any():
            A=P@U@P.T;B=np.zeros((n,n),dtype=object)
        else:
            X=P@U+10*(Q@V);Y=P@V+Q@U
            A=X@P.T+10*(Y@Q.T);B=X@Q.T+Y@P.T
        for v,R in zip(pieces,(A,B)):
            v.append(np.array([int(R[i,j]) for i in range(n) for j in range(i+1)],dtype=object))
    print('Checked all six-vertex Gram factors and the exact diagonal dominance conditions.',flush=True)
    return pieces,delta*K*J**2
def costs(tmp,threads,data):
    # Check the signs independently on equally weighted multipartite graphs.
    # At n >= 11 the diamond probability is < 6/n <= 6/11 < 72/125.
    specs=[tuple(map(int,s.split())) for s in (data/'spec.txt').read_text().splitlines()]
    for k,g,f,r in specs:
        assert k in (4,5) and 0<=g<(1<<(k*(k-1)//2)) and 0<=f<(1<<(1<<k)) and 1<=r<=5
        for n in range(1,12):
            if k==4:
                assert 72*n**3-125*6*(n-1)*(n-2)>=0
            else:
                # Multiplicities of 0,1,2,3 edges in three draws from n disjoint cliques.
                cnt=[(n-1)*(n-2),3*(n-1),0,1]
                avg=sum(x*(6+(3*r*r-r-2)*i-3*r*(r+1)*(i!=0)) for i,x in enumerate(cnt))
                assert avg==6*(n-r)*(n-r-1)>=0
    env=dict(os.environ,OMP_NUM_THREADS=str(threads))
    if data.name=='five':
        subprocess.run(['g++','-O3','-fopenmp','-march=native','-std=c++17',ROOT/'local.cpp','-o',tmp/'local_new'],check=True)
    with open(ROOT/'hosts.g6','rb') as fin,open(tmp/'local.bin','wb') as fout:
        subprocess.run([tmp/'local_new',data/'spec.txt'],check=True,stdin=fin,stdout=fout,env=env)
    return np.fromfile(tmp/'local.bin',dtype='i4').reshape(12346,len(specs))
def six(tmp,threads,blocks,terms,combine,f,hosts):
    meta=readmeta()
    tab=costs(tmp,threads,DATA)
    ell=[tuple(map(int,p)) for p in meta['extra']]
    assert len(ell)==tab.shape[1] and all(ge(a,b) for a,b in ell)
    pieces,unit=gramdata(meta,blocks)
    den=2100*unit
    assert int(meta['denominator'])==den
    G=[combine(v,terms)[1] for v in pieces]
    ex=tab.astype(object)@np.array(ell,dtype=object)
    A=(-1568-75*f)*unit-2100*(G[0]+ex[:,0]*int(meta['scale'])**2)
    B=560*unit-2100*(G[1]+ex[:,1]*int(meta['scale'])**2)
    tight=[];hasher=hashlib.sha256()
    for h,(a,b) in enumerate(zip(A,B)):
        assert type(a)==type(b)==int
        hasher.update(hosts[h]+b' '+str(a).encode()+b' '+str(b).encode()+b'\n')
        if a==b==0:tight.append(h)
        else:
            assert ge(1000000*a-den,1000000*b),(h,hosts[h])
    assert len(tight)==236
    assert [hosts[i] for i in tight]==(DATA/'tight.g6').read_bytes().splitlines()
    assert hasher.hexdigest()==(DATA/'rows.sha256').read_text().strip()
    print('F18 bound (-56+20 sqrt(10))/75. All 12346 rows checked. 236 tight and all others exceed 1/1000000.')
    print('SHA256 for six-vertex rows:',hasher.hexdigest())
    return tight
