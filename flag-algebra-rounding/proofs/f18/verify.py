"""Rebuild all eight-vertex rows with arbitrary-precision Python integers and NumPy object arrays."""
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,gzip,json,os,subprocess
import numpy as np
if not __debug__:raise RuntimeError('Assertions must be enabled')
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'five'
BLOCKS=json.loads(gzip.decompress((ROOT/'all_flags.json.gz').read_bytes()))
def bit(i,j):
    if i>j:i,j=j,i
    return 1<<(j*(j-1)//2+i)
def decode(g):
    return sum(1<<i for i in range(28) if (g[i//6+1]-63)&(32>>(i%6)))
def generate(tmp,threads):
    env=dict(os.environ,OMP_NUM_THREADS=str(threads))
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp',ROOT/'enumerate.cpp','-o',tmp/'enumerate'],check=True)
    with (tmp/'flags').open('w') as out:
        print(len(BLOCKS),file=out)
        for b in BLOCKS:
            print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=out)
    target=sum(bit(0,j) for j in range(1,5))+bit(1,2)
    (tmp/'flags.targets').write_text(str(target)+'\n')
    subprocess.run([tmp/'enumerate',tmp/'flags',ROOT/'hosts.g6',tmp/'terms'],check=True,env=env)
def combine(pieces,terms):
    vec=np.concatenate(pieces)
    hits=[];total=[];p=0
    for _ in range(12346):
        n=int(terms[p]);hits.append(int(terms[p+1]));p+=2
        row=terms[p:p+2*n].reshape(-1,2);p+=2*n
        total.append(int(row[:,1].astype(object) @ vec[row[:,0]]))
    assert p==len(terms)
    return np.array(hits,dtype=object),np.array(total,dtype=object)
def fivegrams(terms,meta):
    pieces=[];a=np.load(DATA/'factors.npz',allow_pickle=False)
    den=int(meta['correction_denominator']);s=int(meta['scale']);b=int(meta['factor_bits'])
    assert den>0 and s>0 and b>0
    ids=meta['indices'];assert len(set(ids))==len(ids)
    for k,bl in enumerate(BLOCKS):
        n=bl['n']
        if k not in ids:
            pieces.append(np.zeros(n*(n+1)//2,dtype=object));continue
        h=ids.index(k)
        e=a['E'+str(h)];l=a['L'+str(h)]
        assert e.dtype.kind==l.dtype.kind=='i'
        E=e.astype(object);L=l.astype(object);d=E.shape[1]
        assert E.shape[0]==n and d==L.shape[0]==L.shape[1]
        M=np.eye(d,dtype=object)*(den*int(meta['reserves'][h]))
        for j,x,y,r in meta['corrections']:
            if h==j:
                assert 0<=x<=y<d
                M[x,y]+=int(r)
                if x!=y:M[y,x]+=int(r)
        assert all(M[i,i]>sum(abs(M[i,j]) for j in range(d) if i!=j) for i in range(d))
        G=E@(M+den*(L@L.T))@E.T
        pieces.append(np.array([int(G[i,j]) for i in range(n) for j in range(i+1)],dtype=object))
    hits,tot=combine(pieces,terms)
    return hits,tot,den*(s<<b)**2
def five(hs,terms,hosts,tmp,threads):
    meta=json.loads((DATA/'certificate.json').read_text())
    assert meta['target']=='6/25' and meta['beta']=='3/4'
    f,g,unit=fivegrams(terms,meta)
    A={(i,j):((hs&bit(i,j))!=0).astype('i4') for i in range(8) for j in range(8) if i!=j}
    h=np.zeros(len(hs),dtype='i4')
    for v in combinations(range(8),5):
        h+=((sum(A[i,j] for i,j in combinations(v,2))==5)&(np.maximum.reduce([sum(A[i,j] for j in v if j!=i) for i in v])==4))
    from sixcheck import costs
    tab=costs(tmp,threads,DATA)
    ell=np.array(meta['extra'],dtype=object)
    assert len(ell)==tab.shape[1] and all(type(x)==int and x>=0 for x in ell)
    cost=tab.astype(object)@ell
    den=840000*unit
    assert den==int(meta['denominator']) and unit%(1<<42)==0
    sl=(6*(den//25)-h.astype(object)*(den//56)-f*3*(den//112)
        -840000*g-cost*(den//(210000<<42)))
    raw=gzip.decompress((DATA/'slacks.txt.gz').read_bytes()).splitlines()
    assert [s.split()[0] for s in raw]==hosts
    assert np.array_equal(sl,np.array([int(s.split()[1]) for s in raw],dtype=object))
    assert min(sl)==0 and sum(sl==0)==83 and min(sl[sl>0])*50000>den
    print('Five-vertex bound 6/25, six-vertex coefficient 3/4, all 12346 rows checked, 83 tight. Positive slacks above 1/50000.')
    return f
def main(tmp,args):
    generate(tmp,args.threads)
    hosts=(ROOT/'hosts.g6').read_bytes().splitlines()
    hs=np.array([decode(s) for s in hosts],dtype='i8')
    terms=np.memmap(tmp/'terms',mode='r',dtype='u4')
    f=five(hs,terms,hosts,tmp,args.threads)
    if args.five_only:return
    from sixcheck import six
    tight=six(tmp,args.threads,BLOCKS,terms,combine,f,hosts)
    from support import check_support
    check_support(tight)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--five-only',action='store_true')
    args=p.parse_args()
    with TemporaryDirectory() as s:main(Path(s),args)
