from pathlib import Path
import sys,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'marg'))
from tables import *
from extra import extra
from math import factorial
def tags(Y):
 z=[]
 for n in (6,5):
    V=np.arange(1<<comb(n,2),dtype='i4');least=V.copy()
    for p in permutations(range(n)):least=np.minimum(least,image(V,p))
    reps,tag=np.unique(least,return_inverse=True)
    val=tag[Y&(len(V)-1)]
    z.append(np.bincount((val+len(reps)*np.arange(Y.shape[1])).ravel()).reshape(-1,len(reps)))
 return z
def marginal(Y):
 A,_=tags(Y)
 m=np.load(here.parent/'cert'/'ex89835p0.npz',allow_pickle=False)['m']
 assert m.dtype=='i8' and m.shape==(162,)
 return A.astype(object)@m[6:].astype(object)
