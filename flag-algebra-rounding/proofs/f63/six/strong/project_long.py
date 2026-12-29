from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'witness'))
from common import combinations,permutations,np
import seeds
from degrees import sub
def edge_data():
    U=seeds.hosts()
    V=np.arange(32768,dtype='i4');least=V.copy()
    for p in permutations(range(6)):least=np.minimum(least,sub(V,p))
    reps,tag=np.unique(least,return_inverse=True)
    assert len(reps)==156
    counts=np.zeros((len(U),156),dtype='i4')
    hits=np.zeros_like(counts)
    rows=np.arange(len(U))
    for a,b in combinations(range(8),2):
        H=tag[sub(U,[k for k in range(8)if k not in (a,b)])]
        counts[rows,H]+=1
        hits[rows,H]+=(U&seeds.bit(a,b))!=0
    assert np.all(counts.sum(1)==28)
    return counts,hits
