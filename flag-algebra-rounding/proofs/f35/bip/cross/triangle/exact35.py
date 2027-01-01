"""Convert and verify integer Gram certificates for the marked vertex."""
from point8 import *
from fractions import Fraction as Q
import pickle
B=1<<39
D0=10**14
ell=6592374733368; up=D0
assert __debug__ and Q(ell,D0)==Q('.06592374733368') and Q(up,D0)==1
def check(cache,z,numbers,link=None):
 H,(A,D,b0)=cache
 assert len(H)==2022 and len(A)==125 and len(D)==10
 assert np.array_equal(z['numbers'],numbers)
 lo,hi,other=[int(x)*10**10 for x in numbers]
 W=z['W'];assert W.dtype==np.int64 and min(W)>=0
 b=b0.astype(object)*D0-ell*5040
 idx=0
 def add(M):
  nonlocal idx
  n=M.shape[1];w=W[idx:idx+n].astype(object);idx+=n
  return w
 def mv(M,w):
  h=M.tocoo()
  vec=np.zeros(M.shape[0],object)
  np.add.at(vec,h.row,h.data.astype(object)*w[h.col])
  return vec
 s=b*B
 for i,(a,c) in enumerate(((lo,hi if hi<D0 else None),(other,None),(ell,up),(ell,up))):
  X,Y=D[i*2:i*2+2]
  u=add(X);v=add(X) if c!=None else np.zeros(len(u),object)
  s+=D0*mv(X,u-v)+mv(Y,(c or 0)*v-a*u)
 for j,x in enumerate(D[8:]):
  v=add(x)
  if link is not None:
   codes=np.array([w for w in range(64)if not any((w&b)==b for b in (7,25,42,52))])
   assert len(v)==len(codes)==41 and np.all(v[(codes & (1 if j==0 else 4))==0]==0)
  s+=D0*mv(x,v)
 assert idx==len(W)
 g=np.zeros(len(H),object)
 for k,T,i,j,keys in A:
  f=z['F'+k];assert f.dtype==np.int64 and f.ndim==2 and len(f)==len(keys)
  y=f.astype(object)
  g+=mv(T,(y@y.T)[i,j])
 if 'cycle' in z:
  from cycle8 import tests
  _,X=tests(H)
  V=z['cycle'];assert V.dtype==np.int64 and min(V)>=0 and len(V)==X.shape[1]
  s+=D0*mv(X,V.astype(object))
 if link is not None:
  marked,R,T,b=link
  assert len(b)==107 and b.dtype==np.int64 and np.all(np.abs(b.astype(object))<2**55)
  v=z['station'];assert v.dtype==np.int64 and len(v)==7
  assert (D[5]!=D[7]).nnz==0
  s+=D0*mv(D[4]-D[6],v.astype(object))
  if not marked:s-=B*(b0.astype(object)*D0-5040*ell)
  s+=(1 if marked else -1)*5040*D0*mv(T,b.astype(object))
  v=s*B+D0*g
  if not marked:
   h=R.tocoo();val=np.zeros(410,dtype=object)
   np.add.at(val,h.row,h.data.astype(object)*v[h.col]);v=val
  bound=Q(int(max(v)),(1 if marked else 8)*5040*B**2*D0)
  print('F35 combined',numbers,'marked'if marked else'unmarked',len(v),bound,float(bound),flush=True)
  assert bound<Q("-.000000230")
  return v
 r=s*B+D0*g
 bound=Q(int(max(r)),5040*B*B*D0)
 print('F35',list(numbers),'counts',len(H),len(A),len(W),'max',bound,float(bound),'worst',int(np.argmax(r)),flush=True)
 assert bound<0
 return s,g

