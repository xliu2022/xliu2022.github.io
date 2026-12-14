"""Recheck the ordinary certificate by full labellings and base-2^17 integer Gram products."""
from fractions import Fraction
from pathlib import Path
import argparse,hashlib,json,gzip,tempfile,subprocess,os
import numpy as np
ROOT=Path(__file__).resolve().parents[1];HERE=ROOT/'forbidden'

def exact_gram(x):
    # Only the most significant digit is signed. Each dot product fits int64.
    base=2**17;digits=[]
    while x.size and np.any((x>=base)|(x<=-base)):
        digits.append(x%base);x=x//base
    digits.append(x);n=x.shape[0];result=np.zeros((n,n),dtype=object)
    for power in range(2*(len(digits)-1),-1,-1):
        v=np.zeros((n,n),dtype=np.int64)
        for i,left in enumerate(digits):
            if 0<=power-i<len(digits):v+=left@digits[power-i].T
        assert len(digits)*x.shape[1]*(base-1)**2<2**62
        result=result*base+v
    return result

def run(folder,threads,tmp):
    meta=json.loads((folder/'verified.json').read_text());flags=json.loads(gzip.decompress((ROOT/'source/flags.json.gz').read_bytes()))
    with (tmp/'flags').open('w') as f:
        print(len(flags),file=f)
        for b in flags:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=f)
    targets=json.loads((ROOT/'source/targets.json').read_text())
    with (tmp/'flags.targets').open('w') as f:
        for edges in targets.values():print(sum(1<<(j*(j-1)//2+i) for i,j in edges),file=f)
    compiler=['g++','-std=c++17','-O3']
    subprocess.run(compiler+['-fopenmp',ROOT/'seed/products_permutation.cpp','-o',tmp/'enumerate'],check=True)
    subprocess.run([tmp/'enumerate',tmp/'flags',ROOT/'source/hosts.g6',tmp/'perms'],check=True,env=dict(os.environ,OMP_NUM_THREADS=str(threads)))
    subprocess.run(compiler+[HERE/'check_patterns.cpp','-o',tmp/'verify_patterns'],check=True)
    subprocess.run([tmp/'verify_patterns',ROOT/'source/hosts.g6',HERE/'patterns.tsv',tmp/'rooted-witnesses'],check=True)
    obs=[s.split() for s in (tmp/'rooted-witnesses').read_text().splitlines()];anchor=json.loads((HERE/'anchors.json').read_text());robust=json.loads((HERE/'robust.json').read_text());h=Fraction(3,40)
    assert [list(map(int,r[1:])) for r in obs if r[0]=='R']==json.loads((HERE/'signatures.json').read_text())
    assert max(int(r[-1]) for r in obs if r[0]=='B')==anchor['four_normal_sets_max']
    assert min(24*h**4*int(r[-2])/Fraction('.273375')+6*h**3*int(r[-1])/Fraction('.405') for r in obs if r[0]=='W')==Fraction(robust['two_root_min'])
    gr=[]
    with np.load(folder/'factors.npz',allow_pickle=False) as z:
        for i,b in enumerate(flags):
            x=z[f'B{i}'];assert x.dtype.kind=='i' and x.shape[0]==b['n'];g=exact_gram(x);gr.extend(g[np.tril_indices(len(x))])
    gr=np.array(gr,dtype=object);raw=np.memmap(tmp/'perms',mode='r',dtype=np.uint32);at=0;den=40320*2**(2*meta['bits']);dig=hashlib.sha256();U=Fraction(meta['upper']);beta=Fraction(meta['largest_slope_at_intercept']);tight=0
    for r in (HERE/'patterns.tsv').read_text().splitlines():
        host,np6,nb,nh,nf=r.split();q=Fraction(int(np6),28)/Fraction('0.273375')+Fraction(int(nb)+int(nh),56)/Fraction('.405')
        size=int(raw[at]);assert int(raw[at+1])==int(nf);at+=8
        records=raw[at:at+2*size].reshape(-1,2);at+=2*size
        val=Fraction(int(nf),28)+Fraction(int(gr[records[:,0]]@records[:,1].astype(object)),den)
        dig.update((str(val)+'\n').encode());assert val+beta*q<=U
        if val+beta*q==U:tight+=1
    assert at==len(raw) and dig.hexdigest()==meta['row_hash'] and tight>=2
    return dict(verified_rows=12346,labelled_permutations=12346*40320,gram_limb_bits=17,row_hash=dig.hexdigest(),equality_rows=tight)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--threads',type=int,default=32);p.add_argument('--out',type=Path);a=p.parse_args()
 with tempfile.TemporaryDirectory() as tmp:v=run(a.folder,a.threads,Path(tmp))
 print(v,flush=True)
 if a.out:a.out.write_text(json.dumps(v,indent=2)+'\n')
