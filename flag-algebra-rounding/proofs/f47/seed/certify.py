"""Freeze a numerical proposal or verify it from integer Gram factors on all hosts."""
import argparse,hashlib,json,gzip
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from sage.all import matrix,ZZ
from tables import ROOT,ELL,load_tables
def freeze(file,folder,mode):
    folder.mkdir(exist_ok=True,parents=True)
    with np.load(file,allow_pickle=False) as data:
        case=int(data['case']);bits=46;factors={}
        for b in range(170):
            z=data[f'b{b}']*(1<<bits);assert np.all(np.isfinite(z)) and abs(z).max(initial=0)<2**62
            v=np.rint(z).astype('i8');factors[f'B{b}']=v[:,np.any(v,axis=0)]
        gamma=Q(str(float(data['gamma'])));rho=Q(str(float(data['rho'])));m=Q(round(float(data['m'])*2**44),2**44)
    assert m>=0 and case in (26,47) and gamma>=0
    np.savez_compressed(folder/'factors.npz',**factors)
    (folder/'model.json').write_text(json.dumps(dict(case=case,mode=mode,bits=bits,m=str(m),rho=str(rho),gamma=str(gamma)),indent=2)+'\n')
def verify(folder,A):
    meta=json.loads((folder/'model.json').read_text());mode=meta['mode'];f=meta['case'];bits=meta['bits'];m=Q(meta['m']);rho=Q(meta['rho']);gam=Q(meta['gamma'])
    assert mode in ('density','full','partial') and f in (26,47) and bits==46 and m>=0 and gam>=0
    bs=json.load(gzip.open(ROOT/'source/flags.json.gz','rt'));den=40320*(1<<(2*bits))
    S=np.zeros(12346,dtype=object)
    with np.load(folder/'factors.npz',allow_pickle=False) as z:
        assert set(z.files)=={f'B{i}' for i in range(170)}
        for b,(B,info) in enumerate(zip(A,bs)):
            v=z[f'B{b}'];assert v.dtype.kind=='i' and len(v)==info['n']
            L=matrix(ZZ,len(v),v.shape[1],v.ravel().tolist());G=L*L.T
            raw=np.array([int(G[i,j]) for i,j in zip(*np.triu_indices(len(v)))],dtype=object)
            idx=np.flatnonzero(np.diff(B.indptr))
            if len(idx):S[idx]+=np.add.reduceat(B.data.astype(object)*raw[B.indices],B.indptr[idx])
    source=(ROOT/f'seed/partial{f}.tsv') if mode=='partial' else (ROOT/f'seed/F{f}-kernel.txt')
    lines=[v.split() for v in source.read_text().splitlines()];hosts=(ROOT/'source/hosts.g6').read_text().splitlines()
    assert [v[0] for v in lines]==hosts and len(hosts)==12346
    scores=[]
    for t,(_,n,b,s,*tail) in zip(S,lines):
        p=Q(int(n),56);ssf=Q(int(t),den)
        if mode=='density':score=p+ssf
        else:
            K=Q(int(b),112)+gam*Q(int(s),560);M=p
            if mode=='partial':
                u,v=map(int,tail);K+=Q(3*u,560);M=Q(v,112)
            score=K-rho*M+m*(p-ELL)+ssf
        scores.append(score)
    top=max(scores);result={'case':f,'mode':mode,'hosts':len(hosts),'max_host':hosts[scores.index(top)],'maximum':str(top),'score_sha256':hashlib.sha256(('\n'.join(map(str,scores))+'\n').encode()).hexdigest()}
    if mode=='density':
        assert ELL<top<ELL+Q(5,10**8);result.update(upper=str(top),gap=str(top-ELL),gap_decimal=float(top-ELL))
    elif mode=='full':
        bound=rho+top/ELL;assert m+bound-rho>=0 and 0<bound
        result.update(seed=str(bound),seed_decimal=float(bound))
    else:
        # Every admissible graphon with density at least L has E[1_F t]>=L^2/360
        # by fixing five labelled roots and duplicating the sixth. For T>0 this
        # yields a conservative bound that does not need a second SDP.
        bound=rho+max(0,top)*360/ELL**2
        result.update(seed=str(bound),seed_decimal=float(bound),strict_at_raw_target=top<0)
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--from',dest='file',type=Path);p.add_argument('--mode',choices=('density','full','partial'));p.add_argument('--out',type=Path)
    a=p.parse_args()
    if a.file:freeze(a.file,a.folder,a.mode)
    res=verify(a.folder,load_tables());data=json.dumps(res,indent=2)+'\n';print(data,end='')
    if a.out:a.out.write_text(data)
