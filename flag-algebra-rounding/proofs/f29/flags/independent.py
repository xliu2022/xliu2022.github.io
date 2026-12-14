"""Compare different literal-order and rooted-subset enumeration algorithms."""
import argparse,os,subprocess,json
from pathlib import Path
from hashlib import sha256
from model import FLAGS,ROOT,raw
import numpy as np
def compare(tmp,threads):
    mask=sum(1<<(max(i,(i+1)%5)*(max(i,(i+1)%5)-1)//2+min(i,(i+1)%5)) for i in range(5))
    (tmp/'spec.targets').write_text(f'{mask} 32767\n')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',FLAGS/'products_permutation.cpp','-o',tmp/'orders'],check=True)
    subprocess.run([tmp/'orders',tmp/'spec',FLAGS/'hosts.g6',tmp/'orders.bin',tmp/'orders-seeds.tsv'],env=dict(os.environ,OMP_NUM_THREADS=str(threads)),check=True)
    names=(FLAGS/'hosts.g6').read_text().splitlines()
    assert [r.split()[0] for r in (tmp/'orders-seeds.tsv').read_text().splitlines()]==names
    t=np.loadtxt(tmp/'orders-seeds.tsv',usecols=range(1,28),dtype=np.int64).reshape(-1,3,3,3)
    for k in (4,5,6):
        t0,den=raw(6,k)
        assert np.array_equal(t0*(40320//(12 if k<6 else 72)), t[:,k-4]*den),k
    p=np.memmap(tmp/'orders.bin',mode='r',dtype='uint32');q=np.memmap(tmp/'rooted.bin',mode='r',dtype='uint32');i=j=ncoord=0
    den=raw(6,6)[1];d=raw(6,6)[0][:,0,0]
    for h in range(len(names)):
        s=int(p[i]);ss=int(q[j]);assert s==ss and int(p[i+1])*den==28*int(d[h]);ncoord+=s
        x=p[i+8:i+8+2*s].reshape(-1,2);y=q[j+1:j+1+2*s].reshape(-1,2)
        assert np.array_equal(x[x[:,0].argsort()],y[y[:,0].argsort()]),h
        i+=8+2*s;j+=1+2*s
    assert i==len(p) and j==len(q)
    report=dict(hosts=len(names),permutations=len(names)*40320,labelled_graphs=2**28,flag_coordinates=ncoord,seed_tables=[4,5,6],all_equal=True)
    print(report,flush=True);(ROOT/'certificates/independent.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('tmp',type=Path);a.add_argument('--threads',type=int,default=16);v=a.parse_args();compare(v.tmp,v.threads)
