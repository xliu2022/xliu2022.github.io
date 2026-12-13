"""Compute every score using Sage integers and full eight-vertex relabellings."""
if not __debug__:raise RuntimeError('Enable Python assertions')
from fractions import Fraction as Q
from pathlib import Path
import os,json,gzip,hashlib,subprocess,tempfile,argparse
import numpy as np
from sage.all import ZZ,matrix
R=Path(__file__).resolve().parents[1];SRC=R/'source';CERT=R/'certificates';ELL=Q(65031104299,10**12)
def verify(tmp,threads,out):
    blocks=json.loads(gzip.decompress((SRC/'flags.json.gz').read_bytes()));assert len(blocks)==170
    with (tmp/'spec').open('w') as fp:
        print(len(blocks),file=fp)
        for b in blocks:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=fp)
    ts=json.loads((SRC/'targets.json').read_text())
    with (tmp/'spec.targets').open('w') as fp:
        for edges in ts.values():print(sum(1<<(int(j)*(int(j)-1)//2+int(i)) for i,j in edges),file=fp)
    cc=tmp/'count';subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp',R/'seed/products_permutation.cpp','-o',cc],check=True)
    subprocess.run([cc,tmp/'spec',SRC/'hosts.g6',tmp/'products'],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    table=np.memmap(tmp/'products',mode='r',dtype=np.uint32);names=(SRC/'hosts.g6').read_text().splitlines()
    assert len(names)==12346;values={}
    for f in (34,62):
        rows=[x.split() for x in (R/f'seed/F{f}-kernel.txt').read_text().splitlines()]
        assert [x[0] for x in rows]==names
        meta=json.loads((CERT/f'F{f}.json').read_text())
        assert meta['case']==f and Q(meta['ell'])==ELL and Q(meta['gamma'])==1 and meta['bits']==40
        m=Q(meta['m']);rho=Q(meta['rho']);assert m>=0 and rho==Q(1,100000)
        grams=[]
        with np.load(CERT/f'F{f}.npz',allow_pickle=False) as z:
            assert set(z.files)=={f'B{i}' for i in range(170)}
            for i,b in enumerate(blocks):
                v=z[f'B{i}'];n=b['n'];assert v.dtype.kind=='i' and v.shape[0]==n
                B=matrix(ZZ,n,v.shape[1],v.ravel().tolist());G=B*B.T
                grams.extend(int(G[k,l]) for k in range(n) for l in range(k+1))
        values[f]=(m,rho,np.array(grams,dtype=object),list(ts).index(str(f)),rows,[])
    off=0;denom=40320*2**80
    for h in range(len(names)):
        z=int(table[off]);pvals=table[off+1:off+8];off+=8
        row=table[off:off+2*z].reshape(-1,2);off+=2*z;count=row[:,1].astype(object)
        for f,(m,rho,g,key,rs,score) in values.items():
            _,n,b,s=rs[h];p=Q(int(n),56);assert p*28==int(pvals[key])
            K=Q(int(b),112)+Q(int(s),1512)
            score.append(K-rho*p+m*(p-ELL)+Q(int(count@g[row[:,0]]),denom))
    assert off==len(table);results={}
    for f,(m,rho,g,key,rs,scores) in values.items():
        T=max(scores);res=rho+T/ELL
        assert 0<res<(Q(4 if f==34 else 5,10**6)) and m+res-rho>=0
        raw=''.join(str(a)+'\n' for a in scores).encode()
        with gzip.GzipFile(str(out.parent/f'F{f}-scores.txt.gz'),'wb',mtime=0) as fp:fp.write(raw)
        results[str(f)]=dict(bound=str(res),decimal=float(res),max_score=str(T),max_host=names[scores.index(T)],m=str(m),score_sha256=hashlib.sha256(raw).hexdigest(),hosts=len(names))
    out.write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=16);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    with tempfile.TemporaryDirectory() as d:verify(Path(d),a.threads,a.out)
