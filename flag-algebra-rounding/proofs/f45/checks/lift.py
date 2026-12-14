"""Build rational Gram-mixture corrections; verify against every ten-host's existing exact slack."""
import json,sys,argparse,hashlib,shutil
from fractions import Fraction as F
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'flags'));from counts import OLD,eight_counts
sys.path.insert(0,str(OLD/'seed'));from tables import load_tables
L=F(345600,7174453);D=630*90*40320*2**92
def coefficients(cache,tables=None):
    dest=ROOT/'certificates/lifts';spec=json.loads((dest/'mix.json').read_text());z=np.load(OLD/'source/F45-base.npz');weights=list(map(int,(OLD/'certificates/upper45-weights.tsv').read_text().split()))
    A=load_tables() if tables is None else tables;names=sorted({n for s in spec for n in s['weights']});deltas={}
    for name in names:
        fpath=dest/(name+'.npz');bank=np.load(fpath,allow_pickle=False);dif=np.zeros(12346,dtype=object)
        for k in range(169):
            if f'i{k}' not in bank:continue
            v=z[f'L{k}'];new=v.copy();idx=bank[f'i{k}'];new[idx]=bank[f'f{k}'];assert len(set(idx))==len(idx) and (0<=idx).all() and (idx<len(v)).all()
            X=v.astype(object);Y=new.astype(object);G=Y@Y.T-X@X.T
            vec=np.array([int(G[i,j]) for i,j in zip(*np.triu_indices(len(v)))],dtype=object)
            P=A[k];at=np.flatnonzero(np.diff(P.indptr));dif[at]+=np.add.reduceat(P.data.astype(object)*vec[P.indices],P.indptr[at])
        deltas[name]=dif
    V=eight_counts();allrows=[]
    for s in spec:
        T=F(sum(s['weights'].values()),s['den']);assert 0<=T<=min(1+F(w,2**46) for w in weights) and min(s['weights'].values())>=0
        cnt=V[:,1:].sum(axis=1) if s['family']=='all' else V[:,[3,4]].sum(axis=1)
        den=40320*2**92;num=sum(w*deltas[n] for n,w in s['weights'].items())+s['eta']*cnt.astype(object)*(den//28);assert den%28==0
        unit=s['den']*(den//2**48);ceil=np.array([-((-int(u))//unit) for u in num],dtype='i8');allrows.append(ceil)
    path=cache/'lift_rows.txt'
    with path.open('w') as f:
        print(len(spec),file=f)
        for row in allrows:print(*row,file=f)
    return path
