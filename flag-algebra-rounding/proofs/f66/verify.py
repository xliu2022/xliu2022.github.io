"""Exact verification with integer Gram products and all eight-vertex orders."""
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
import argparse, gzip, json, os, subprocess, sys
import numpy as np
if not __debug__: raise RuntimeError('Assertions must be enabled')
ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'p3isolates'
D=666439612789528437816921614638519522361868288000000000
U=40320<<80
BLOCKS=json.loads(gzip.decompress((ROOT/'all_flags.json.gz').read_bytes()))
def bit(i,j):
    if i>j:i,j=j,i
    return 1<<(j*(j-1)//2+i)
def decode(g):
    return sum(1<<i for i in range(28) if (g[i//6+1]-63)&(32>>(i%6)))
def generate(tmp,threads):
    env=dict(os.environ,OMP_NUM_THREADS=str(threads))
    for prog in ['enumerate','catalog']:
        subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp',ROOT/(prog+'.cpp'),'-o',tmp/prog],check=True)
    for n,path in [(7,ROOT/'h7.g6'),(8,DATA/'hosts.g6')]:
        subprocess.run([tmp/'catalog',str(n),path,tmp/f'map{n}',tmp/f'aut{n}'],check=True,env=env)
    with (tmp/'flags').open('w') as out:
        print(len(BLOCKS),file=out)
        for b in BLOCKS:
            print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=out)
    target=sum(bit(i,j) for i,j in combinations(range(5),2) if (i,j) not in {(0,1),(0,2)})
    (tmp/'flags.targets').write_text(str(target)+'\n')
    subprocess.run([tmp/'enumerate',tmp/'flags',DATA/'hosts.g6',tmp/'terms'],check=True,env=env)
def squares(z,terms):
    pieces=[]
    for k,b in enumerate(BLOCKS):
        n=b['n'];key=f'F{k}'
        if key not in z:
            pieces.append(np.zeros(n*(n+1)//2,dtype=object));continue
        m=z[key];assert m.ndim==2 and m.shape[0]==n and m.dtype.kind=='i'
        a=m.astype(object)
        g=a @ a.T
        pieces.append(np.array([int(g[i,j]) for i in range(n) for j in range(i+1)],dtype=object))
    vec=np.concatenate(pieces)
    hits=[];total=[];p=0
    for _ in range(12346):
        n=int(terms[p]);hits.append(int(terms[p+1]));p+=2
        row=terms[p:p+2*n].reshape(-1,2);p+=2*n
        total.append(int(row[:,1].astype(object) @ vec[row[:,0]]))
    assert p==len(terms)
    return np.array(hits,dtype='i8'),np.array(total,dtype=object)
def joint(tmp,hs,sl,terms,deg,c):
    z=np.load(ROOT/f'joint{deg}.npz',allow_pickle=False)
    hits,tot=squares(z,terms)
    w=z['weights'].astype(object)
    assert z['weights'].dtype.kind=='i' and w.shape==(1044,8) and w.min()>=0
    cost=np.zeros(len(hs),dtype=object)
    lookup=np.memmap(tmp/'map7',mode='r',dtype='u2')
    if deg:
        for k in range(8):
            vs=[v for v in range(8) if v!=k]
            m=sum(((hs&bit(vs[i],vs[j]))!=0).astype('i8')*bit(i,j) for i,j in combinations(range(7),2))
            for i in vs:
                d=sum((hs&bit(i,j))!=0 for j in vs if j!=i)
                cost+=w[lookup[m],d]*(1000*((hs&bit(i,k))!=0)-deg)
    den=U*D*c.denominator*28*56*1000*(1<<38)
    slack=sl*(den//D)-tot*(den//U)-hits.astype(object)*c.numerator*(den//(28*c.denominator))-cost*(den//(56000<<38))
    print("audit",sum(slack<0),float(min(slack)/den),sum(slack==0),np.argmin(slack),sum(hits>0),flush=True)
    assert min(slack)>=0 and np.array_equal(slack==0,sl==0)
    assert min(slack[slack>0])*11000>den and sum(slack==0)==37
    print('joint',deg,'/1000',c,'tight',sum(slack==0),'min positive > 1/11000',min(slack[slack>0])*11000>den,flush=True)
    return hits
def main(tmp,args):
    if not args.reuse:generate(tmp,args.threads)
    hosts=(DATA/'hosts.g6').read_bytes().splitlines()
    hs=np.array([decode(s) for s in hosts],dtype='i8')
    lookup=np.memmap(tmp/'map8',mode='r',dtype='u2')
    assert np.array_equal(lookup[hs],np.arange(len(hs)))
    opp=lookup[((1<<28)-1)^hs]
    lines=gzip.decompress((DATA/'slacks.txt.gz').read_bytes()).splitlines()
    assert [l.split()[0] for l in lines]==hosts
    sl=np.array([int(l.split()[1]) for l in lines],dtype=object)[opp]
    terms=np.memmap(tmp/'terms',mode='r',dtype='u4')
    hits=joint(tmp,hs,sl,terms,0,Q(3,25))
    assert np.array_equal(hits,joint(tmp,hs,sl,terms,135,Q(9,10)))
    assert np.array_equal(hits,joint(tmp,hs,sl,terms,85,Q(169,200)))
    assert sum(sl*336<D*hits.astype(object))==3 and sum(hits>0)==1293
    from seed import certify
    certify(hs,terms,hits,squares)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=24)
    p.add_argument('--tmp',type=Path)
    p.add_argument('--reuse',action='store_true')
    args=p.parse_args()
    if args.tmp:
        args.tmp.mkdir(exist_ok=True)
        main(args.tmp,args)
    else:
        assert not args.reuse
        with TemporaryDirectory() as s:main(Path(s),args)
