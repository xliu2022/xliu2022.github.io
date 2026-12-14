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
def main(tmp,threads,folders):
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
    for f in sorted({json.loads((folder/'model.json').read_text())['case'] for folder in folders}):
        subprocess.run([classifier,str(f),S/'hosts.g6',ROOT/f'seed/F{f}-kernel.txt',S/f'base{f}.txt'],check=True)
    for folder in folders:
        meta=json.loads((folder/'model.json').read_text());f=meta['case'];mode=meta['mode']
        G=[]
        with np.load(folder/'factors.npz',allow_pickle=False) as z:
            assert set(z.files)=={f'B{k}' for k in range(len(flags))}
            for j,b in enumerate(flags):
                arr=z[f'B{j}'];assert arr.dtype.kind=='i' and arr.shape[0]==b['n']
                Q=arr.astype(object);G.extend((Q@Q.T)[np.tril_indices(b['n'])])
        gram=np.array(G,dtype=object);m=F(meta['m']);rho=F(meta['rho']);l={74:F(360,7381),45:F(345600,7174453)}[f];gamma=F(meta['gamma'])
        assert meta['bits']==46 and m>=0 and gamma>=0
        obs=(ROOT/f'seed/F{f}-kernel.txt').read_text().splitlines()
        markers={r[0] for s in (S/'marker45.tsv').read_text().splitlines() if (r:=s.split())[1]==r[2] and int(r[2]) and r[4]=='1'}
        assert len(markers)==4
        score=[];offset=0
        for name,line in zip(names,obs):
            k=int(data[offset]);offset+=1;idx=data[offset:offset+2*k].reshape(-1,2);offset+=2*k
            v=F(int(idx[:,1].astype(object)@gram[idx[:,0]]),40320*2**92)
            a=line.split();assert a[0]==name;n,b,s=map(int,a[1:4]);p=F(n,56)
            if mode=='full':value=F(b,112)+gamma*F(s,{74:504,45:40824}[f])+(m-rho)*p-m*l+v
            elif mode=='marker':value=-int(name in markers)-rho+m*(p-l)+v
            else:raise ValueError(mode)
            score.append(value)
        assert offset==len(data) and len(score)==len(names)
        raw=''.join(str(v)+'\n' for v in score).encode();h=hashlib.sha256(raw).hexdigest();ref=json.loads((folder/'verified.json').read_text())
        assert h==ref['score_sha256'] and str(max(score))==ref['maximum']
        reports[folder.name]={'row_sha256':h,'verified_rows':len(score)}
    return reports
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=12);p.add_argument('--out',type=Path);p.add_argument('folders',nargs='+',type=Path);args=p.parse_args()
    with tempfile.TemporaryDirectory() as t:s=json.dumps(main(Path(t),args.threads,args.folders),indent=2)+'\n'
    print(s,end='')
    if args.out:args.out.write_text(s)
