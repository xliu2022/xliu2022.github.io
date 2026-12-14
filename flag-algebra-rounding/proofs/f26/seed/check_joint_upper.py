"""Check a nonnegative combination of seed costs and rational flag squares on every order-eight host."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb,lcm
import hashlib,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BANKS={'seed26':('source/previous/seed26/factors.npz','B'),'density26':('source/previous/density26/factors.npz','B'),
       'seed47':('source/previous/seed47/factors.npz','B'),'base47':('source/F47-base.npz','L')}

def exact_score(weights,counts,flags,names):
    tau=Q(weights['tau_ppm'],10**6);weight_scale=1<<int(weights['bits']);ws=weights['weights'];ell=Q(480,11111)
    assert set(ws)<=set(BANKS)|{'marker'} and all(type(v) is int and v>=0 for part in ws.values() for v in part.values())
    sizes=[b['n'] for b in flags];grams=[np.zeros((d,d),dtype=object) for d in sizes]
    for name,(fname,prefix) in BANKS.items():
        with np.load(ROOT/fname,allow_pickle=False) as archive:
            for key,k in ws.get(name,{}).items():
                i=int(key);assert 0<=i<len(sizes);B=archive[f'{prefix}{i}'];assert B.shape[0]==sizes[i] and B.dtype.kind=='i'
                B=B.astype(object);grams[i]+=k*(B@B.T)
    packed=np.concatenate([G[np.tril_indices(G.shape[0])] for G in grams]);denS=weight_scale*40320*2**92
    marker=(ROOT/'source/markers.txt').read_text().splitlines();d=[]
    for line in marker:
        name,k,au,*_=line.split();k=int(k);d.append(comb(8,k)*comb(8-k,2)*int(au))
    assert all(0<=int(k)<len(d) for k in ws['marker'])
    markers=(ROOT/'seed/markers.tsv').read_text().splitlines();assert len(markers)==len(names)==12346
    common=lcm(denS,d[0],*(10*tau.denominator*weight_scale*v for v in d));den=common//denS
    vals=[];offset=0
    for h,line in enumerate(markers):
        a=line.split();assert a[0]==names[h];a=list(map(int,a[1:]));raw=a[0]*(common//d[0]);n=int(counts[offset]);offset+=1
        pos=counts[offset:offset+2*n].reshape(-1,2);offset+=2*n
        raw+=int(pos[:,1].astype(object)@packed[pos[:,0]])*den
        for key,w in ws['marker'].items():
            j=int(key);p,b,s=a[3*j:3*j+3];raw+=w*((5*b+s)*tau.denominator-10*tau.numerator*p)*(common//(10*d[j]*tau.denominator*weight_scale))
        vals.append(raw)
    assert offset==len(counts)
    bound=Q(max(vals),common);digest=hashlib.sha256(''.join(str(int(v))+'\n' for v in vals).encode()).hexdigest()
    return dict(tau=str(tau),host_count=len(names),upper=str(bound),gap=str(bound-ell),common_denominator=str(common),
                row_numerators_sha256=digest,maximizing_host=names[vals.index(max(vals))],
                weight_file_sha256=hashlib.sha256(json.dumps(weights,sort_keys=True).encode()).hexdigest())
