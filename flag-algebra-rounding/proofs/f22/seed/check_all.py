"""Re-enumerate all hosts, evaluate both dyadic SOS certificates in exact arithmetic."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
import argparse,gzip,json,hashlib,os,subprocess,tempfile
from pathlib import Path
from fractions import Fraction as Q
from math import lcm
import numpy as np
from sage.all import ZZ,matrix
R=Path(__file__).resolve().parents[1]; src=R/'source';cert=R/'certificates'
def make_input(tmp):
    blocks=json.loads(gzip.decompress((src/'flags.json.gz').read_bytes()))
    with (tmp/'flags').open('w') as out:
        print(len(blocks),file=out)
        for b in blocks:
            print(b['t'],b['root'],b['n'],len(b['flag']),file=out);print(*b['flag'],file=out)
    targets=json.loads((src/'original-targets.json').read_text())
    (tmp/'flags.targets').write_text(''.join(str(sum(1<<(max(int(i),int(j))*(max(int(i),int(j))-1)//2+min(int(i),int(j))) for i,j in E))+'\n' for E in targets.values()))
    return blocks,list(targets).index('22')
def grams(blocks,kind):
    meta=json.loads((cert/f'{kind}.json').read_text());out=[]
    with np.load(cert/f'{kind}.npz',allow_pickle=False) as z:
        assert set(z.files)=={f'B{i}' for i in range(len(blocks))}
        for i,b in enumerate(blocks):
            f=z[f'B{i}'];n=b['n'];assert f.dtype.kind=='i' and f.shape[0]==n
            M=matrix(ZZ,n,f.shape[1],f.reshape(-1).tolist());G=M*M.T
            out.extend(int(G[i,j]) for i in range(n) for j in range(i+1))
    return np.array(out,dtype=object),Q(meta['m']),40320*2**(2*meta['bits'])
def main(tmp,threads,outpath):
    blocks,case=make_input(tmp);names=(src/'hosts.g6').read_text().splitlines()
    exe=tmp/'enum';subprocess.run(['g++','-O3','-march=native','-fopenmp',str(R/'seed/products_permutation.cpp'),'-o',str(exe)],check=True)
    path=tmp/'counts.bin';subprocess.run([exe,tmp/'flags',src/'hosts.g6',path],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    table=np.memmap(path,dtype=np.uint32,mode='r');rows=[json.loads(x) for x in (R/'seed/hosts8.jsonl').read_text().splitlines()]
    assert names==[x['graph6'] for x in rows] and len(names)==12346
    K=[(Q(x['K0']),Q(x['K1'])) for x in rows];ell=Q(61731041963,10**12)
    res={};both=[]
    for kind in ('seed','edge'):
        v,m,gd=grams(blocks,kind);assert m>=0;both.append((kind,v,m,gd,[]))
    offset=0
    for h,(p,k) in enumerate(K):
        n=int(table[offset]);assert int(table[offset+1+case])==28*p;offset+=8
        vals=table[offset:offset+2*n].reshape(-1,2);offset+=2*n;counts=vals[:,1].astype(object)
        edges=sum(((ord(names[h][1+j//6])-63)>>(5-j%6))&1 for j in range(28))
        for kind,v,m,gd,scores in both:
            sq=Q(int(counts@v[vals[:,0]]),gd)
            obs=k-p/10000 if kind=='seed' else Q(291,1000)-Q(edges,28)
            scores.append(obs+m*(p-ell)+sq)
    assert offset==len(table)
    for kind,v,m,gd,scores in both:
        high=max(scores)
        if kind=='seed':
            bound=Q(1,10000)+high/ell;assert bound<Q(1,19000) and m+bound-Q(1,10000)>=0
            # Move the constant endpoint residual into the legal multiplier.
            assert high+(Q(1,10000)-bound)*ell==0
        else:
            bound=Q(291,1000)-high;assert bound>Q(29,100)
        res[kind]=dict(m=str(m),maximum=str(high),achieved_at=names[scores.index(high)],derived_bound=str(bound),approx=float(bound),hosts=len(scores),score_sha256=hashlib.sha256(''.join(str(x)+'\n' for x in scores).encode()).hexdigest())
        with gzip.GzipFile(str(outpath.parent/f'{kind}-host-scores.txt.gz'),'wb',mtime=0) as f:f.write(''.join(str(x)+'\n' for x in scores).encode())
    outpath.write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=20);p.add_argument('--output',type=Path,required=True)
    opt=p.parse_args()
    with tempfile.TemporaryDirectory() as d:main(Path(d),opt.threads,opt.output)
