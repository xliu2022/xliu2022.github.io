"""Literal permutations, schoolbook integer dots and direct fixed-role counts."""
from pathlib import Path
import argparse,subprocess,struct,json,gzip
from fractions import Fraction as Q
from hashlib import sha256
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;ELL=Q(1553113928107,10**14)
def check(tmp,name):
    cert=ROOT/'certificates';meta=None if name=='base' else json.loads((cert/name/'model.json').read_text());bits=46 if meta is None else meta['bits']
    factors=cert/'base.npz' if meta is None else cert/name/'proposal.npz';out=tmp/(name+'-factors.bin')
    with np.load(factors,allow_pickle=False) as z,out.open('wb') as fp:
        fp.write(struct.pack('=I',170))
        for j in range(170):
            B=z[f'B{j}'];assert B.dtype==np.int64;fp.write(struct.pack('=II',*B.shape));fp.write(np.ascontiguousarray(B).tobytes())
    path=tmp/(name+'-dots.txt');subprocess.run([tmp/'integer_dots',out,tmp/'orders.bin',path],check=True)
    direct=(tmp/'orders-seeds.tsv').read_text().splitlines()
    with gzip.open(cert/(name+'-scores.txt.gz'),'rt') as f:known=list(map(Q,f))
    rows=[];stats=np.memmap(tmp/'stationary-second.bin',dtype='i4',mode='r').reshape(12346,2120)
    for h,line in enumerate(path.read_text().splitlines()):
        cnt,dot=map(int,line.split());p=Q(cnt,28);S=Q(dot,40320<<2*bits)
        if meta is None:val=p+S
        else:
            assert meta['k']==4 and meta['mode']=='square' and meta['center']=='1/6' and meta['gamma']=='1'
            vals=list(map(int,direct[h].split()[1:10]));rho=Q(meta['rho']);m=Q(meta['m']);assert rho>0 and m>=0
            # 12 labelled P4 patterns, squared weight: two witnesses, one witness, or no witnesses.
            normal=Q(12,40320);w,e,s=[normal*(Q(vals[j],36)-Q(vals[j+3],3)+vals[j+6]) for j in range(3)]
            val=S+m*(p-ELL)-rho*w+e/2+s/6
            for (mode,g,hfun),mult in meta['stationary']:
                assert mode=='min' and hfun in (170,204,240) and Q(mult)>=0
                ar=int(stats[h,2112+g]);hit=int(stats[h,64+256*g+hfun])
                val+=Q(mult)*(hit-ELL*ar)/40320
        assert val==known[h],(name,h);rows.append(val)
    assert len(rows)==12346
    if meta is not None:assert max(rows)<0
    return dict(hosts=len(rows),maximum=str(max(rows)),scores_sha256=sha256((''.join(str(v)+'\n' for v in rows)).encode()).hexdigest())
def run(tmp):
    subprocess.run(['g++','-std=c++17','-O3','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=signed-integer-overflow',HERE/'scores_integer.cpp','-o',tmp/'integer_dots'],check=True)
    result={name:check(tmp,name) for name in ('base','plainseed')};print(result,flush=True)
    (ROOT/'certificates/second-exact.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tmp',type=Path);run(p.parse_args().tmp)
