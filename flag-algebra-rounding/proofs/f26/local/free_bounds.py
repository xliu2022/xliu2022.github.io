from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from math import factorial,ceil
import argparse,json,numpy as np
from mass_bounds import tensors,sqrt_up
HERE=Path(__file__).resolve().parent
def compute(ppms,marks=2):
    data=defaultdict(dict)
    d=5-marks;mode='free' if marks==2 else 'fork'
    for line in (HERE/f'F26-{mode}.tsv').read_text().splitlines():
        a=list(map(int,line.split()));data[tuple(a[:marks])][tuple(a[marks:marks+10])]=a[marks+10:]
    ns=list(next(iter(data.values())));Gs,_=tensors(ns,d)
    rows=[np.array([v[n] for n in ns],dtype='int64').T for v in data.values()]
    w=np.concatenate(rows)
    assert int(abs(w).sum(axis=1).max())**2*max(int(abs(g).max()) for g in Gs[1:])<2**63
    squared=[(w*(w@g)).sum(axis=1) for g in Gs[1:]]
    out={}
    for m in ppms:
        eta=Q(m,10**6);M=[Q(0),Q(0)]
        for i,base in enumerate(w.sum(axis=1)):
            val=Q(int(base),10**d)+sum(sqrt_up(Q(int(z[i]),factorial(j)**2*10**(2*d-j))*eta**j) for j,z in enumerate(squared,1))
            h=int(i%11!=0);M[h]=max(M[h],val)
        out[m]=[str(Q(ceil(z*10**8),10**8)) for z in M]
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--marks',type=int,default=2);a=p.parse_args();out=compute([0,10,16,30,50,75,100,200,300,647],a.marks);print(out)
    if a.out:a.out.write_text(json.dumps(out,indent=2)+'\n')
