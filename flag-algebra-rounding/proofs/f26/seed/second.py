"""Independent root-subset products and a six-subset classifier derived from edge lists."""
if not __debug__:raise RuntimeError('Enable Python assertions')
from itertools import permutations,combinations
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import hashlib,gzip,json,subprocess,os,argparse,tempfile
import numpy as np
ROOT=Path(__file__).resolve().parents[1];C=ROOT/'certificates';S=ROOT/'source'
def bit(i,j):return max(i,j)*(max(i,j)-1)//2+min(i,j)
def main(tmp,threads,folders,joint=()):
    names=(S/'hosts.g6').read_text().splitlines();assert len(set(names))==12346
    flags=json.loads(gzip.decompress((S/'flags.json.gz').read_bytes()))
    with (tmp/'flags').open('w') as fp:
        print(len(flags),file=fp)
        for b in flags:
            t=b['t'];q=(8-t)//2;flag=b['flag'];assert len(flag)==1<<(q*t+q*(q-1)//2)
            for j in range(q-1):
                order=list(range(t+q));order[t+j:t+j+2]=order[t+j:t+j+2][::-1]
                wires=[bit(order[i],order[v])-t*(t-1)//2 for v in range(t,t+q) for i in range(v)]
                image=[0]*len(flag)
                for k in range(1,len(flag)):
                    l=k&-k;image[k]=image[k^l]|1<<wires[l.bit_length()-1]
                assert all(flag[k]==flag[v] for k,v in enumerate(image))
            print(t,b['root'],b['n'],len(flag),*flag,file=fp)
    exe=tmp/'enum';subprocess.run(['g++','-std=c++17','-fopenmp','-O3',ROOT/'seed/products_rooted.cpp','-o',exe],check=True)
    subprocess.run([exe,tmp/'flags',S/'hosts.g6',tmp/'data'],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    data=np.memmap(tmp/'data',mode='r',dtype=np.int32);reports={}
    classifier=tmp/'classifier'
    subprocess.run(['g++','-O3','-std=c++17',ROOT/'seed/independent_kernels.cpp','-o',classifier],check=True)
    for f in (26,47):
        subprocess.run([classifier,str(f),S/'hosts.g6',ROOT/f'seed/F{f}-kernel.txt',ROOT/f'seed/partial{f}.tsv'],check=True)
    for folder in folders:
        meta=json.loads((folder/'model.json').read_text());f=meta['case'];mode=meta['mode']
        G=[]
        with np.load(folder/'factors.npz',allow_pickle=False) as z:
            assert set(z.files)=={f'B{k}' for k in range(len(flags))}
            for j,b in enumerate(flags):
                arr=z[f'B{j}'];assert arr.dtype.kind=='i' and arr.shape[0]==b['n']
                Q=arr.astype(object);G.extend((Q@Q.T)[np.tril_indices(b['n'])])
        gram=np.array(G,dtype=object);m=F(meta['m']);rho=F(meta['rho']);l=F(480,11111);gamma=F(meta['gamma'])
        assert meta['bits']==46 and m>=0 and gamma>=0
        obs=(ROOT/(f'seed/partial{f}.tsv' if mode=='partial' else f'seed/F{f}-kernel.txt')).read_text().splitlines()
        score=[];offset=0
        for name,line in zip(names,obs):
            k=int(data[offset]);offset+=1;idx=data[offset:offset+2*k].reshape(-1,2);offset+=2*k
            v=F(int(idx[:,1].astype(object)@gram[idx[:,0]]),40320*2**92)
            a=line.split();assert a[0]==name;n,b,s=map(int,a[1:4]);p=F(n,56)
            if mode=='density':value=p+v
            elif mode=='full':value=F(b,112)+gamma*F(s,560)+(m-rho)*p-m*l+v
            elif mode=='partial':value=F(b,112)+gamma*F(s,560)+3*F(int(a[4]),560)-rho*F(int(a[5]),112)+m*(p-l)+v
            else:raise ValueError(mode)
            score.append(value)
        assert offset==len(data) and len(score)==len(names)
        raw=''.join(str(v)+'\n' for v in score).encode();h=hashlib.sha256(raw).hexdigest();ref=json.loads((folder/'verified.json').read_text())
        assert h==ref['score_sha256'] and str(max(score))==ref['maximum']
        if mode=='density':assert F(ref['upper'])==max(score)
        if mode=='full':assert gamma==1 and F(ref['seed'])==rho+max(score)/l and m>=0 and max(score)>=0
        reports[folder.name]={'row_sha256':h,'verified_rows':len(score)}
    if joint:
        from check_joint_upper import exact_score
        for path in joint:
            score=exact_score(json.loads(path.read_text()),data,flags,names)
            reports['joint_'+path.stem]=score
    return reports
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=12);p.add_argument('--out',type=Path);p.add_argument('--joint',action='append',default=[],type=Path);p.add_argument('folders',nargs='*',type=Path);args=p.parse_args()
    with tempfile.TemporaryDirectory() as t:s=json.dumps(main(Path(t),args.threads,args.folders,args.joint),indent=2)+'\n'
    print(s,end='')
    if args.out:args.out.write_text(s)
