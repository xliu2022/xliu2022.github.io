"""Rooted lower-bound hypotheses, integer proof, no equality or flip requirements."""
from exact35 import *
from cycle8 import tests
from independent35 import compare
import os,subprocess,tempfile
def verify(c,z,numbers):
 H,(A,D,b0)=c
 assert np.array_equal(z['numbers'],numbers)
 lo,hi,th,mode=numbers
 assert mode in (0,1,2)
 threshold=th*10**6
 W=z['W'];assert W.dtype==np.int64 and min(W)>=0
 y=b0 if mode else np.array(D[6].sum(1)).ravel()
 s=(y.astype(object)*D0-5040*threshold)*B
 def mv(M,v):
  g=M.tocoo();p=np.zeros(len(H),dtype=object)
  np.add.at(p,g.row,v[g.col]*g.data.astype(object))
  return p
 off=0
 def read(n):
  nonlocal off
  off+=n
  return W[off-n:off].astype(object)
 for i in range(4 if mode else 2):
  X,Y=D[2*i:2*i+2]
  if i>=2 or lo:
   v=read(X.shape[1])
   s+=D0*mv(X,v)-(threshold if i>=2 else lo*10**10)*mv(Y,v)
  if i==0 and hi<10000:
   v=read(X.shape[1]);s+=hi*10**10*mv(Y,v)-D0*mv(X,v)
 assert len(W)==off
 if mode<=1:
  tags,T=tests(H)
  v=z['cycle'];assert v.dtype==np.int64 and min(v)>=0 and len(v)==len(tags)
  s+=D0*mv(T,v.astype(object))
 g=np.zeros(len(H),object)
 for name,M,i,j,t in A:
  f=z['F'+name];assert f.dtype==np.int64 and len(f)==len(t) and f.ndim==2
  q=f.astype(object)
  g+=mv(M,(q@q.T)[i,j])
 r=s*B+g*D0
 value=Q(int(max(r)),5040*D0*B**2)
 print('F35 lean',numbers,'upper',value,float(value),'index',int(np.argmax(r)),flush=True)
 assert value<0
 if mode==2:
  assert numbers==(0,3100,6592374,2) and len(W)==431+14
  # Here W[-14:] consists of the two disjoint type tests on the rooted densities.
  a=Q(sum(map(int,W[-14:].reshape(2,7).max(1))),B)
  eta=Q(1,10**7)
  error=(1+a)*Q(5,12)
  assert Q(ell,D0)>=Q(threshold,D0) and a<Q('4.74')
  assert error<Q('2.40') and Q('2.40')*eta<Q('.000000279')<-value
  print('low31 sum of group maxima',a,'error/eta <=',error,float(error),flush=True)
if __name__=='__main__':
 H=reps();cache=H,obj(H)
 with tempfile.TemporaryDirectory()as td:
  tmp=Path(td)
  subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-fopenmp',here/'audit35.cpp','-o',tmp/'check'],check=True)
  subprocess.run([tmp/'check',tmp/'raw',tmp/'maps'],check=True)
  compare(cache,tmp/'raw')
  from jointproof import links,joint
  R,T=links(H,tmp/'maps')
  joint(cache,R,T,'tfcycle',(3100,10000,3100),True)
 verify(cache,np.load(here/'certificates'/'low31.npz',allow_pickle=False),(0,3100,6592374,2))
 print('PASS F35 triangle-free reduction using only upper bound 1')
