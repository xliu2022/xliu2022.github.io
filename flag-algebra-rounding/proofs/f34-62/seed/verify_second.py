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
def colors(case):
    edges={34:['01','02','03','04','12','15'],62:['01','03','04','05','12','13','45']}[case]
    coords={34:[0,1,5,4,4,3],62:[0,1,3,5,4,4]}[case]
    perm={}
    for p in permutations(range(6)):
        val=sum(1<<bit(p[int(i)],p[int(j)]) for i,j in edges)
        perm.setdefault(val,[]).append(tuple(coords[p.index(i)] for i in range(6)))
    assert len(perm)==360 and all(len(x)==2 for x in perm.values())
    # Decode each labelling of F directly into the ordered classes of the observed six points.
    def target(i,j):
        if i==j:return None if i<3 else int(case==62)
        if i//3==j//3:return int(i<3)
        return int(abs(i-j)!=3)
    patterns={}
    for g,options in perm.items():
        assert options[0]==options[1]  # Swapping terminal twins fixes the colors.
        pat=options[0]
        rows=[[target(i,t) for t in pat] for i in range(6)]
        patterns[g]=[min(range(6),key=lambda i:sum(v is not None and v!=((a>>j)&1) for j,v in enumerate(rows[i]))) for a in range(64)]
    return target,patterns
def native_rows(names):
    maps={f:colors(f) for f in (34,62)}
    subsets=[]
    for U in combinations(range(8),6):
        x,y=sorted(set(range(8))-set(U))
        subsets.append(([bit(U[i],U[j]) for j in range(6) for i in range(j)],[bit(x,u) for u in U],[bit(y,u) for u in U],bit(x,y)))
    def read(g,positions):return sum(((g>>b)&1)<<k for k,b in enumerate(positions))
    values={f:[] for f in maps}
    for h in names:
        g=sum(int(bool((ord(h[1+b//6])-63)&(32>>(b%6))))<<b for b in range(28))
        vals={f:[0,0,0] for f in maps}
        for sub,left,right,xy in subsets:
            m=read(g,sub)
            for f,(target,colorset) in maps.items():
                if m not in colorset:continue
                mapping=colorset[m];i,j=mapping[read(g,left)],mapping[read(g,right)];t=target(i,j)
                v=vals[f];v[0]+=2;v[1]+=2*int(t is not None and t!=((g>>xy)&1))
                v[2]+=2*(27*int(i==j)-3*(i//3+j//3+2)+5)
        for f in maps:values[f].append(vals[f])
    return values
def main(tmp,threads):
    names=(S/'hosts.g6').read_text().splitlines();assert len(set(names))==12346;observ=native_rows(names)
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
    for f in (34,62):
        G=[]
        with np.load(C/f'F{f}.npz',allow_pickle=False) as z:
            assert set(z.files)=={f'B{k}' for k in range(len(flags))}
            for j,b in enumerate(flags):
                arr=z[f'B{j}'];assert arr.dtype.kind=='i' and arr.shape[0]==b['n']
                Q=arr.astype(object);G.extend((Q@Q.T)[np.tril_indices(b['n'])])
        gram=np.array(G,dtype=object)
        meta=json.loads((C/f'F{f}.json').read_text());m=F(meta['m']);rho=F(1,100000);l=F(65031104299,10**12)
        assert F(meta['rho'])==rho and F(meta['ell'])==l and meta['bits']==40 and F(meta['gamma'])==1 and m>=0
        weights=[F(1,40320*2**80),(m-rho)/56,F(1,112),F(1,1512),-m*l]
        den=lcm(*(v.denominator for v in weights));a,b,c,d,e=[int(den*v) for v in weights]
        rows=[line.split() for line in (ROOT/f'seed/F{f}-kernel.txt').read_text().splitlines()]
        assert len(rows)==len(names);score=[];off=0
        for name,rec,obs in zip(names,rows,observ[f]):
            assert rec[0]==name and list(map(int,rec[1:]))==obs
            n=int(data[off]);off+=1;idx=data[off:off+2*n].reshape(-1,2);off+=2*n
            total=idx[:,1].astype(object)@gram[idx[:,0]]
            p,x,y=obs;score.append(F(a*total+b*p+c*x+d*y+e,den))
        assert off==len(data)
        raw=''.join(str(s)+'\n' for s in score).encode()
        assert raw==gzip.decompress((C/f'F{f}-scores.txt.gz').read_bytes())
        T=max(score);bound=rho+T/l;assert bound<(4 if f==34 else 5)*F(1,10**6) and m+bound-rho>=0
        reports[str(f)]={'bound':str(bound),'row_sha256':hashlib.sha256(raw).hexdigest(),'verified_rows':len(names)}
    return reports
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=12);p.add_argument('--out',type=Path);args=p.parse_args()
    with tempfile.TemporaryDirectory() as t:s=json.dumps(main(Path(t),args.threads),indent=2)+'\n'
    print(s,end='')
    if args.out:args.out.write_text(s)
