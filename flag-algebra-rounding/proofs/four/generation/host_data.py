"""Enumerate hosts, the equality layers and the eleven signed incidence vectors."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import subprocess
import sys

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'certificate'))
from verify import nauty


def graph6(mask):
    data=[71]
    for pos in range(0,28,6):
        chunk=sum(((mask>>(pos+j))&1)<<(5-j) for j in range(6))
        data.append(63+chunk)
    return bytes(data)


def canonical(lines):
    raw=b'\n'.join(lines)+b'\n'
    return subprocess.check_output([nauty('labelg'),'-q'],input=raw).splitlines()


def main():
    graphs=subprocess.check_output([nauty('geng'),'-qk','8']).splitlines()
    indices={g:i for i,g in enumerate(canonical(graphs))}
    assert len(indices)==len(graphs)==6431
    edges={tuple(sorted((i,(i+1)%8))) for i in range(8)} | {(0,4),(1,5)}
    entries=defaultdict(lambda:np.zeros((11,3),dtype=np.int64))
    levels={}
    for parts in combinations_with_replacement(range(8),8):
        power=sum((p&2)!=0 for p in parts)
        multiplicity=factorial(8)//prod(factorial(parts.count(i)) for i in range(8))
        w=multiplicity*(1<<(power//3))
        k=power%3
        base=0
        eligible=[]
        for j,v in enumerate(parts):
            for i,u in enumerate(parts[:j]):
                bit=1<<(j*(j-1)//2+i)
                if u!=v and (u,v) not in edges:
                    base |= bit
                if u in (2,3) and v in (6,7):
                    eligible.append((i,j,bit))
        levels[base]=0
        entries[base][0,k]+=w
        entries[base][1,k]+=w*power
        for i,j,bit in eligible:
            h=base^bit
            levels[h]=min(levels.get(h,1),1)
            if parts[i]==2 and parts[j]==6:
                for group in range(4):
                    mass=w*sum(p%4==group for p in parts)
                    entries[h][2+group,k]+=mass
                    entries[base][2+group,k]-=mass
        for (i,j,e),(a,b,f) in combinations(eligible,2):
            two=base^e^f
            levels[two]=min(levels.get(two,2),2)
            shared_vertex=i==a or j==b
            shared_parts=int(parts[i]==parts[a])+int(parts[j]==parts[b])
            column=(6 if shared_vertex else 8)+2-shared_parts
            entries[two][column,k]+=w
            entries[base][column,k]+=w
            entries[base^e][column,k]-=w
            entries[base^f][column,k]-=w
    masks=list(levels)
    layer=np.full(len(graphs),9,dtype=np.int8)
    relations=np.zeros((len(graphs),11,3),dtype=np.int64)
    for mask,name in zip(masks,canonical(map(graph6,masks))):
        row=indices[name]
        layer[row]=min(layer[row],levels[mask])
        if mask in entries:
            relations[row]+=entries[mask]
    assert np.bincount(layer)[[0,1,2,9]].tolist()==[249,215,371,5596]
    quads=list(combinations(range(8),4))
    quad_masks=[sum(1<<(j*(j-1)//2+i) for i,j in combinations(s,2)) for s in quads]
    objective=[]
    for g in graphs:
        mask=sum(((g[1+i//6]-63)>>(5-i%6)&1)<<i for i in range(28))
        objective.append(sum(mask&sub==0 for sub in quad_masks))
    Path('all.g6').write_bytes(b'\n'.join(graphs)+b'\n')
    np.savez('hosts.npz',graphs=graphs,nind=objective)
    np.save('lev.npy',layer)
    np.save('relations.npy',relations)


if __name__=='__main__':
    main()
