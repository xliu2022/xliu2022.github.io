"""Exact integer flag squares, host by host, for the unconditioned penalized objective."""
import hashlib,gzip,json,argparse
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from patterns import ROOT,HERE,L,T,scores

def freeze(source,folder,bits=46):
    folder.mkdir(parents=True,exist_ok=True)
    with np.load(source,allow_pickle=False) as z:
        Z={}
        for i in range(170):
            x=np.rint(z[f'b{i}']*(2.**bits));assert np.all(np.isfinite(x)) and np.max(abs(x),initial=0)<2**62
            v=x.astype('i8');Z[f'B{i}']=v[:,np.any(v!=0,axis=0)]
        np.savez_compressed(folder/'factors.npz',**Z)
def exact_rows(data,factors,bits):
    flags=json.loads(gzip.decompress((ROOT/'source/flags.json.gz').read_bytes()));vec=[]
    with np.load(factors,allow_pickle=False) as f:
        assert set(f.files)=={f'B{i}' for i in range(len(flags))}
        for i,b in enumerate(flags):
            v=f[f'B{i}'];assert v.dtype.kind=='i' and v.shape[0]==b['n']
            x=v.astype(object);g=x@x.T;vec.extend(g[np.tril_indices(len(v))])
    gram=np.array(vec,dtype=object)
    d=np.memmap(data,mode='r',dtype=np.int32);a=0;vals=[];den=40320*2**(2*bits)
    for rec in (HERE/'patterns.tsv').read_text().splitlines():
        n=int(d[a]);f=d[a+1:a+1+2*n].reshape(-1,2);a+=1+2*n
        vals.append(F(int(f[:,1].astype(object)@gram[f[:,0]]),den)+F(int(rec.split()[4]),28))
    assert a==len(d) and len(vals)==12346
    return vals
def audit(data,folder,bits=46):
    vals=exact_rows(data,folder/'factors.npz',bits);q=scores();names=(ROOT/'source/hosts.g6').read_text().splitlines()
    pos=[i for i,h in enumerate(q) if h];zero=[i for i,h in enumerate(q) if not h];i=max(zero,key=vals.__getitem__);U=vals[i]
    j=min(pos,key=lambda j:(U-vals[j])/q[j]);beta=(U-vals[j])/q[j];assert beta>0
    ceiling=max(v+f*beta for f,v in zip(q,vals));assert ceiling==U
    s=max(range(len(q)),key=lambda j:vals[j]+q[j]/1000)
    return dict(bits=bits,host_count=len(vals),row_hash=hashlib.sha256(''.join(str(r)+'\n' for r in vals).encode()).hexdigest(),upper=str(U),gap=str(U-L),intercept_host=names[i],largest_slope_at_intercept=str(beta),slope_host=names[j],upper_Q_at_p_ge_L=str((U-L)/beta),upper_at_one_per_mille=str(vals[s]+q[s]/1000),one_per_mille_host=names[s],requested_inequality_certified=vals[s]+q[s]/1000<=T)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('data',type=Path);p.add_argument('folder',type=Path);p.add_argument('--freeze',type=Path);p.add_argument('--bits',type=int,default=46);p.add_argument('--write',action='store_true');a=p.parse_args()
 if a.freeze:freeze(a.freeze,a.folder,a.bits)
 m=audit(a.data,a.folder,a.bits);out=a.folder/'verified.json'
 if a.write:out.write_text(json.dumps(m,indent=2)+'\n')
 else:assert m==json.loads(out.read_text())
 print(m['host_count'],float(F(m['gap'])),float(F(m['largest_slope_at_intercept'])),float(F(m['upper_Q_at_p_ge_L'])),m['requested_inequality_certified'],flush=True)
