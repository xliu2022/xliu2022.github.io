"""Check sums of squares and all 12,346 rational host inequalities."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import argparse,os,gzip,json,subprocess
import numpy as np
from model import ROOT,FLAGS,ELL,raw

def products(tmp,threads):
    blocks=json.load(gzip.open(FLAGS/'flags.json.gz','rt'))
    with (tmp/'spec').open('w') as o:
        print(len(blocks),file=o)
        for b in blocks:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=o)
    subprocess.run(['g++','-std=c++17','-O3','-fopenmp',FLAGS/'products_rooted.cpp','-o',tmp/'count'],check=True)
    subprocess.run([tmp/'count',tmp/'spec',FLAGS/'hosts.g6',tmp/'rooted.bin'],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)

def gram(file,bits,table):
    blocks=json.load(gzip.open(FLAGS/'flags.json.gz','rt'));vec=[]
    with np.load(file,allow_pickle=False) as z:
        assert set(z.files)=={f'B{i}' for i in range(170)}
        for j,block in enumerate(blocks):
            v=z[f'B{j}'];n=block['n'];assert v.dtype.kind=='i' and v.shape[0]==n
            # Object arrays use unbounded Python integers for every product and sum.
            B=v.astype(object);M=B@B.T;vec.extend(M[np.tril_indices(n)])
    vec=np.array(vec,dtype=object);p=np.memmap(table,mode='r',dtype=np.uint32);start=0;out=[];den=40320*2**(2*bits)
    for _ in range(12346):
        size=int(p[start]);r=p[start+1:start+1+2*size].reshape(-1,2);start+=1+2*size;out.append(F(int(r[:,1].astype(object)@vec[r[:,0]]),den))
    assert start==len(p);return out

def verify(name,table):
    density,dd=raw(6,6);ps=[F(int(row),dd) for row in density[:,0,0]];names=(FLAGS/'hosts.g6').read_text().splitlines()
    if name=='base':
        G=gram(ROOT/'certificates/base.npz',46,table);scores=[p+s for p,s in zip(ps,G)];report={'upper':str(max(scores)),'decimal':float(max(scores))}
    else:
        work=ROOT/'certificates'/name;meta=json.loads((work/'model.json').read_text());k=meta['k'];r=F(meta['rho']);m=F(meta['m']);gamma=F(meta['gamma']);center=F(meta['center']);assert m>=0 and gamma>=0
        G=gram(work/'proposal.npz',meta['bits'],table);values,den=raw(6,k);weights={'plain':(1,0,0),'single':(0,1,0),'double':(0,0,1),'square':(center**2,-2*center,1)}[meta['mode']];scores=[]
        for rawv,p,sg in zip(values,ps,G):
            D,E,S=(sum(w*int(x) for w,x in zip(weights,column))/F(den) for column in rawv.T)
            scores.append(E/2+gamma*S/6-r*D+m*(p-ELL)+sg)
        if meta.get('stationary'):
            from optimality import UPPER,numerators
            if any(key[0]=='max' for key,v in meta['stationary']):
                old=F(json.loads((ROOT/'certificates/base-verified.json').read_text())['upper']);assert old<=UPPER
            ints=np.zeros(len(scores),dtype=object);from math import lcm
            zz=[(key,F(val)) for key,val in meta['stationary']];assert all(v>=0 for _,v in zz)
            denv=lcm(*(v.denominator for _,v in zz))*lcm(UPPER.denominator,ELL.denominator)
            for key,v in zz:
                vec,factor,vec2=numerators(table.with_name('stationary.bin'),key)
                ints+=vec.astype(object)*int(v*denv)
                if vec2 is not None:ints+=vec2.astype(object)*int(v*denv*factor)
            scores=[z+F(int(y),40320*denv) for z,y in zip(scores,ints)]
        mx=max(scores);report={'max_score':str(mx),'decimal':float(mx),'rho':str(r),'gamma':str(gamma),'strict':mx<0}
    out=ROOT/'certificates';report.update(hosts=len(scores),maximum_host=names[scores.index(max(scores))],sha256=sha256((''.join(str(v)+'\n' for v in scores)).encode()).hexdigest());(out/(name+'-verified.json')).write_text(json.dumps(report,indent=2)+'\n')
    with gzip.GzipFile(str(out/(name+'-scores.txt.gz')),'wb',mtime=0) as f:f.write((''.join(str(v)+'\n' for v in scores)).encode())
    print(name,report,flush=True);return report
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tmp',type=Path);p.add_argument('names',nargs='*');p.add_argument('--build',action='store_true');p.add_argument('--threads',type=int,default=24);a=p.parse_args();a.tmp.mkdir(exist_ok=True,parents=True)
    if a.build:products(a.tmp,a.threads)
    for n in a.names:verify(n,a.tmp/'rooted.bin')
