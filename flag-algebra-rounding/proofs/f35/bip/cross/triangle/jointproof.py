"""Couple the table with a special point to the one with eight ordinary points."""
from exact35 import *
from cycle8 import tests
import sys
def links(H,raw):
 # Independently supplied C++ minima, one per choice of marked vertex.
 U=np.fromfile(raw,dtype=np.int32).reshape(len(H),9)
 idx=np.searchsorted(H,U[:,1:])
 assert np.array_equal(H[idx],U[:,1:]) and np.array_equal(H,U[:,1])
 reps,where,ids=np.unique(idx.min(1),return_index=True,return_inverse=True)
 assert len(reps)==410
 p,q=np.unique(U[:,0],return_inverse=True)
 assert len(p)==107
 T=sp.coo_matrix((np.ones(len(H),dtype=np.int64),(np.arange(len(H)),q.ravel())),shape=(len(H),107)).tocsr()
 R=sp.coo_matrix((np.ones(3280,dtype=np.int64),(np.repeat(np.arange(410),8),idx[where].ravel())),shape=(410,len(H))).tocsr()
 assert np.all(R.sum(1)==8) and np.array_equal(np.sort(idx,axis=1),np.sort(idx[where][ids.ravel()],axis=1))
 return R,T
def joint(cache,R,T,title,numbers,cy):
 z=np.load(here/'certificates'/(title+'.npz'),allow_pickle=False)
 density=flips=station=0
 # Each draw selects one type in each group of 7, 41, or 7 multipliers.
 D=cache[1][1]
 for key in [5,7]:
  assert D[key].shape==(2022,7) and np.all(D[key].sum(1)==5040) and D[key].min()>=0
 assert D[8].shape==D[9].shape==(2022,41)
 for side in ['','G']:
  v={k[len(side):]:z[k]for k in z.files if k.startswith(side) and (k.startswith('G')==bool(side))}
  assert ('cycle'in v)==(not side and cy)
  # The final 110 entries are the density and flip terms only.
  assert len(v['W'])==2374+431*(v['numbers'][1]<10000)
  w=v['W']
  density+=sum(map(int,w[-110:-82].reshape(4,7).max(1)))
  flips+=sum(map(int,w[-82:].reshape(2,41).max(1)))
  station+=max(abs(int(t)) for t in v['station'])
  check(cache,v,numbers if side=='' else (numbers[2],10000,numbers[2]),link=(not side,R,T,z['link']))
 a,b,c=Q(density,B),Q(flips,B),Q(station,B)
 eta=Q(1,10**7)
 error=(1+a)*Q(5,12)+b/15+c/6
 print(title,'sums of group maxima for density, deletion, stationarity',a,b,c,'error/eta <=',error,float(error),flush=True)
 assert a<Q('0.47') and b<Q('0.000001') and c<24
 assert error<Q('4.60')

