"""Independent check of each dyadic eight-host correction from root-subset products."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations
import argparse,gzip,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT/'prior'
def main(tmp):
    spec=json.loads((ROOT/'certificates/lifts/mix.json').read_text());root=ROOT/'certificates/lifts'
    baseline=np.load(OLD/'source/F45-base.npz');names={k for s in spec for k in s['weights']}
    bank={k:np.load(root/(k+'.npz')) for k in names};flags=json.load(gzip.open(OLD/'source/flags.json.gz','rt'));coords=[[] for s in spec]
    for i,flag in enumerate(flags):
        n=flag['n']
        f=baseline[f'L{i}'] if i<169 else np.zeros((n,0),dtype='i8')
        M=f.astype(object);GG=M@M.T
        mats=[]
        for k in names:
            d=bank[k];u=f.copy()
            if f'i{i}' in d:u[d[f'i{i}']]=d[f'f{i}']
            Y=u.astype(object);mats.append((k,Y@Y.T-GG))
        for v,s in enumerate(spec):
            score=sum(s['weights'][k]*mat for k,mat in mats if k in s['weights']);coords[v].extend(score[np.tril_indices(n)].tolist())
    arrays=[np.asarray(x,dtype=object) for x in coords];del coords
    cfg=(tmp/'lift_rows.txt').read_text().splitlines();assert int(cfg[0])==len(spec);expected=[list(map(int,line.split())) for line in cfg[1:]]
    # Use an upper-triangle-by-row isomorphism classifier, separately from the search.
    data=json.loads((ROOT/'certificates/template_data.json').read_text())['forbidden_prime_graphs'];position={p:j for j,p in enumerate(combinations(range(6),2))}
    lookup={}
    for name in data:
        for p in permutations(range(6)):
            w=sum(1<<position[tuple(sorted((p[i],p[j])))] for i,j in data[name]['edges']);lookup[w]=name
    small=[[(s[j]*(s[j]-1)//2+s[i]) for i,j in combinations(range(6),2)] for s in combinations(range(8),6)]
    rec=np.memmap(tmp/'rooted.bin',dtype='i4',mode='r');at=0;D0=40320*2**92
    for h,name in enumerate((OLD/'source/hosts.g6').read_text().splitlines()):
        bits=[(ord(c)-63)>>(5-j)&1 for c in name[1:] for j in range(6)]
        six=[lookup.get(sum(bits[t]<<j for j,t in enumerate(ss))) for ss in small]
        n=int(rec[at]);at+=1;v=rec[at:at+2*n].reshape(-1,2);at+=2*n
        for k,s in enumerate(spec):
            count=sum(t is not None for t in six) if s['family']=='all' else sum(t in ('E^_O','E`EG') for t in six)
            d=int(v[:,1].astype(object)@arrays[k][v[:,0]])
            a=F(s['eta']*count,28*s['den'])+F(d,D0*s['den']);scaled=a*2**48;assert -((-scaled.numerator)//scaled.denominator)==expected[k][h]
    assert len(rec)==at;print('PASS independent Gram and six-subset arithmetic for every eight-host lift')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tmp',type=Path);main(p.parse_args().tmp)
