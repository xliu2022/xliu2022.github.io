"""Root-subset counter, exact Python-integer Grams, independent seed embeddings."""
if not __debug__:
    raise RuntimeError("Exact checks require Python assertions. Run without -O or -OO.")
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
from math import lcm
from functools import reduce
import argparse,gzip,hashlib,json,os,subprocess,tempfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
C=ROOT/'certificates'
def offset(i,j):
    return max(i,j)*(max(i,j)-1)//2+min(i,j)
def check_flags(t,flag):
    q=(8-t)//2
    # Adjacent transpositions generate all permutations of the tail.
    for a in range(q-1):
        order=list(range(t+q));order[t+a],order[t+a+1]=order[t+a+1],order[t+a]
        dest=[offset(order[i],order[j])-t*(t-1)//2 for j in range(t,t+q) for i in range(j)]
        remap=[0]*len(flag)
        for x in range(1,len(flag)):
            bit=x&-x;remap[x]=remap[x^bit]|1<<dest[bit.bit_length()-1]
        assert all(flag[x]==flag[z] for x,z in enumerate(remap))
def main(tmp,threads):
    blocks=json.loads(gzip.decompress((ROOT/'source/flags.json.gz').read_bytes()))
    with (tmp/'flags').open('w') as out:
        print(len(blocks),file=out)
        for b in blocks:
            t,n,flag=b['t'],b['n'],b['flag'];check_flags(t,flag)
            print(t,b['root'],n,len(flag),file=out);print(*flag,file=out)
    exe=tmp/'rooted';out=tmp/'data'
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(ROOT/'seed/products_rooted.cpp'),'-o',str(exe)],check=True)
    subprocess.run([exe,tmp/'flags',ROOT/'source/hosts.g6',out],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    data=np.memmap(out,dtype=np.int32,mode='r')
    base=F(61731041963,10**12);certs={}
    for kind in ('seed','edge'):
        meta=json.loads((C/f'{kind}.json').read_text());assert F(meta['threshold'])==base
        w=F(meta['m']);assert w>=0 and meta['bits']==40 and meta['squares']==len(blocks)
        with np.load(C/f'{kind}.npz',allow_pickle=False) as z:
            assert set(z.files)=={f'B{k}' for k in range(len(blocks))}
            grams=[]
            for j,b in enumerate(blocks):
                B=z[f'B{j}'];assert B.dtype.kind=='i' and B.shape[0]==b['n']
                # Object arrays multiply arbitrary-size Python ints, not machine ints.
                B=B.astype(object);G=B@B.T
                grams.extend(G[np.tril_indices(b['n'])])
        gd=40320*2**(2*meta['bits'])
        weights=(F(1,gd),)+((F(1,224*18), (w-F(1,10000))/224,-w*base) if kind=='seed' else
                             (-F(1,28),w/224,F(291,1000)-w*base))
        denom=lcm(*(x.denominator for x in weights))
        coeff=[int(denom*x) for x in weights]
        certs[kind]=(np.array(grams,dtype=object),denom,coeff,[])
    rows=[json.loads(line) for line in (ROOT/'seed/hosts8.jsonl').read_text().splitlines()]
    names=(ROOT/'source/hosts.g6').read_text().splitlines();assert len(names)==len(rows)==12346
    idx=0
    for name,row in zip(names,rows):
        size,p,k,edges=map(int,data[idx:idx+4]);idx+=4
        assert row['graph6']==name and F(row['K0'])==F(p,224) and F(row['K1'])==F(k,224*18)
        pairs=data[idx:idx+2*size].reshape(-1,2);idx+=2*size
        mult=pairs[:,1].astype(object)
        for kind,(vec,den,u,scores) in certs.items():
            square=mult@vec[pairs[:,0]]
            scores.append(F(u[0]*square+u[1]*(k if kind=='seed' else edges)+u[2]*p+u[3],den))
    assert idx==len(data)
    primary=json.loads((C/'verified-sdp.json').read_text());result={}
    for kind,(_,_,_,scores) in certs.items():
        raw=''.join(str(s)+'\n' for s in scores).encode()
        assert raw==gzip.decompress((C/f'{kind}-host-scores.txt.gz').read_bytes())
        mx=max(scores);bound=(F(1,10000)+mx/base if kind=='seed' else F(291,1000)-mx)
        if kind=='seed':
            assert bound<F(1,19000) and F(primary[kind]['m'])+bound-F(1,10000)>=0
        else:assert bound>F(29,100)
        assert F(primary[kind]['derived_bound'])==bound and F(primary[kind]['maximum'])==mx
        result[kind]=dict(rows=len(scores),score_sha256=hashlib.sha256(raw).hexdigest(),bound=str(bound))
    return result
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--threads',type=int,default=16);a.add_argument('--output',type=Path);opts=a.parse_args()
    with tempfile.TemporaryDirectory() as d:result=main(Path(d),opts.threads)
    s=json.dumps(result,indent=2)+'\n';print(s,end='')
    if opts.output:opts.output.write_text(s)
