"""Reconstruct old eight/nine-point scores and check the new ten-point upper by integer arithmetic."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import concurrent.futures,gzip,json,os,shutil,subprocess,tempfile,sys,argparse
import numpy as np
from tables import ROOT,load_tables
S=ROOT/'source';C=ROOT/'certificates';DEN=90*40320*2**92;L=F(345600,7174453)
def run(temp,threads,tables=None):
    env=dict(os.environ,OMP_NUM_THREADS=str(threads));lookup_in=temp/'map8.bin'
    def invoke(a,**kw):return subprocess.run(list(map(str,a)),env=env,check=True,**kw)
    def cc(name,source):
        exe=temp/name;invoke(['g++','-O3','-fopenmp','-ftrapv','-march=native','-std=c++17',ROOT/'seed'/source,'-o',exe]);return exe
    A=load_tables() if tables is None else tables;F8=np.load(S/'F45-base.npz',allow_pickle=False);fac9=np.load(S/'F45-one.npy',allow_pickle=False).astype(object)
    w=np.loadtxt(C/'upper45-weights.tsv',dtype='i8');assert len(w)==169 and min(w)>=-2**46
    names=(S/'hosts.g6').read_text().splitlines();lines=(ROOT/'seed/F45-kernel.txt').read_text().splitlines();den8=DEN//90
    nums=np.array([int(s.split()[1])*(den8//56) for s in lines],dtype=object);change=np.zeros(len(nums),dtype=object)
    for j in range(169):
        f=F8[f'L{j}'];assert f.dtype.kind=='i';Q=f.astype(object);G=Q@Q.T;v=np.array([int(G[h,k]) for h,k in zip(*np.triu_indices(len(f)))],dtype=object)
        a=A[j];used=np.flatnonzero(np.diff(a.indptr));vals=np.add.reduceat(a.data.astype(object)*v[a.indices],a.indptr[used])
        nums[used]+=vals;change[used]+=vals*int(w[j])
    assert F(max(nums),den8)==F(10018297203217999288468360265,207973926599943886183052869632)
    correction=[-((-int(u)*90)//2**96) for u in change] # ceil(DEN/2^50 times the dyadic 8-point perturbation)
    assert max(map(abs,correction))<2**63
    five=np.loadtxt(C/'upper45-square.tsv',dtype='i8');assert five.shape==(34,34)
    G=five.astype(object)@five.astype(object).T
    largest_five=max(map(abs,G.flat))
    assert 126*largest_five<2**63
    config=temp/'config';config.write_text(' '.join(map(str,list(G[np.tril_indices(34)])+correction))+'\n')
    geng=shutil.which('geng') or str(Path(sys.executable).parent/'geng')
    enum=cc('eight','catalog.cpp');invoke([enum,8,S/'hosts.g6',lookup_in,temp/'orbit8'])
    cat9=temp/'h9.g6'
    with cat9.open('wb') as out:invoke([geng,'-q',9],stdout=out)
    raw=cc('one','one_root.cpp');invoke([raw,cat9,temp/'flag9'])
    names9=cat9.read_bytes().splitlines();assert len(names9)==274668
    masks=np.array([sum(((s[1+i//6]-63)>>(5-i%6)&1)<<i for i in range(36)) for s in names9],dtype='u8')
    ids=np.memmap(lookup_in,mode='r',dtype='u2');ninebase=np.zeros(len(masks),dtype=object)
    for missing in range(9):
        v=[i for i in range(9) if i!=missing];code=np.zeros(len(masks),dtype='u8')
        for i,j in combinations(range(8),2):code|=((masks>>(v[j]*(v[j]-1)//2+v[i]))&1)<<(j*(j-1)//2+i)
        ninebase+=nums[ids[code]]
    G=fac9@fac9.T;v=G[np.tril_indices(90)];data=np.memmap(temp/'flag9',dtype='u2',mode='r');at=0
    for h in range(len(masks)):
        n=int(data[at]);cells=data[at+1:at+1+2*n].reshape(-1,2);at+=1+2*n
        assert cells[:,1].sum()==315
        ninebase[h]+=1152*(v[cells[:,0]]@cells[:,1].astype(object))
    assert at==len(data) and F(max(ninebase),DEN//10)==F(43279043261072473873601475777749,898447362911757588310788396810240)
    nine=temp/'nine.tsv'
    with nine.open('w') as fp:
        for name,score in zip(names9,ninebase):print(name.decode(),score,0,0,file=fp)
    def generate(j):
        p=temp/f'chunk-{j:02d}.g6'
        with p.open('wb') as fp:invoke([geng,'-q',10,f'{j}/32'],stdout=fp)
        return p
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(32,threads)) as ex:parts=list(ex.map(generate,range(32)))
    with nine.open() as fp:
        largest_nine=max(abs(int(line.split()[1])) for line in fp)
    largest_ten=(6300*largest_nine + 5*2**64*126*largest_five
                 + 14*2**50*45*max(map(abs,correction)))
    assert largest_ten<2**127
    scan=cc('scan' ,'squares10.cpp');res=invoke([scan,lookup_in,nine,(L*DEN).__floor__(),temp,config,*parts],capture_output=True).stdout.decode().split()
    cnt,num,host=res;U=F(int(num),630*DEN);old=F(6816449312941677133489239005040511,141505459658601820158949172497612800)
    assert int(cnt)==12005168 and L<U<old
    return dict(lower=str(L),upper=str(U),gap=str(U-L),gap_decimal=float(U-L),previous_ten_upper=str(old),previous_gap_decimal=float(old-L),ten_hosts=int(cnt),maximum_host=host)
