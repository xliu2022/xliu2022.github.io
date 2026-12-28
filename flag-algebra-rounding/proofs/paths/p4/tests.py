"""Integer verification of the Hessian tests."""
from itertools import combinations, permutations
from pathlib import Path
from fractions import Fraction
import numpy as np
import numba as nb
from nine import generate
from odd import proj,project,bit,edges
if not __debug__:raise RuntimeError("Enable assertions")
nb.set_num_threads(min(10,nb.get_num_threads()))
rd=Path(__file__).resolve().parent
def paths():
    codes=list(combinations(range(9),4))
    ids={x:i for i,x in enumerate(codes)}
    P=np.array([int(sorted(sum(x>>bit(i,j)&1 for j in range(4) if j!=i)for i in range(4))==[1,1,2,2]) for x in range(64)])
    return codes,ids,P
@nb.njit(parallel=True,cache=False)
def table_cnd(gs,R,C,P,F):
    M=np.empty((len(gs),2),np.int64)
    for i in nb.prange(len(gs)):
        h=0;v=0
        for j in range(len(R)):
            if P[proj(gs[i],R[j])]:
                for k in range(len(C[j])):
                    u=proj(gs[i],C[j,k,0])
                    w=proj(gs[i],C[j,k,1])
                    h+=F[u]*F[w]
                    v+=P[u]*P[w]
        M[i,0]=h;M[i,1]=v
    return M
def cut():
    R=[];C=[]
    for y,z in combinations(range(9),2):
        for pair in combinations([a for a in range(9)if a not in (y,z)],2):
            R.append(edges((y,z)+pair))
            T=[a for a in range(9)if a not in (y,z)+pair]
            c=[]
            for x in T:
                for u in combinations([a for a in T if a!=x],2):
                    v=tuple(a for a in T if a!=x and a not in u)
                    c.append([edges((x,y)+u),edges((x,z)+v)])
            C.append(c)
    R=np.array(R,np.int32);C=np.array(C,np.int32)
    c=[0,-1704,852,690,1236,-792,6588,1876,852,690,-1380,0,1308,6384,4794,492,1236,-792,1308,6384,-984,-3752,6822,-5796,6588,1876,4794,492,6822,-5796,-2616,-2472]
    F=np.array(c+c[::-1],np.int64)
    P=paths()[2]
    assert len(R)*len(C[0])==22680
    assert (abs(F).max()**2)*22680<2**61
    for j in range(64):
        assert F[j]==F[project(j,(0,1,3,2))]
        assert sum(int(F[project(j,(0,)+p)])for p in permutations((1,2,3)))==6*6000*P[j]
    return R,C,P,F
