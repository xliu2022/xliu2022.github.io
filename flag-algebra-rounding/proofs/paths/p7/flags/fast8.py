"""Checked integer score evaluation, including partial column lists."""
import numpy as np
def gram(f):
 # Split integers into two limbs so integer matrix products cannot overflow.
 assert f.ndim==2 and f.dtype==np.int64 and f.shape[1]<=272
 assert np.all((-2**42<=f)&(f<=2**42))
 a,b=np.divmod(f,2**21)
 # Limb absolute values <= 2^21, fewer than 2^9 terms in each inner product.
 cross=a@b.T
 return ((a@a.T).astype(object)*2**42+(cross+cross.T).astype(object)*2**21+(b@b.T).astype(object))
def eight(tmp,bs,tag,skip=0):
 with np.load(str(tag)+'.npz',allow_pickle=False) as z:
  v=[]
  for i,b in enumerate(bs):
   f=z['F'+str(i)]
   assert f.shape[0]==b['n']
   v.append(gram(f[:,skip:])[np.tril_indices(b['n'])])
 v=np.concatenate(v)
 t=np.memmap(tmp/'coeff',mode='r',dtype='u4')
 p=0;hits=0;ans=[]
 for i in range(12346):
  n,h=map(int,t[p:p+2]);p+=2
  assert h in (0,1,2,8)
  ix,m=t[p:p+2*n].reshape(-1,2).T
  p+=2*n;hits+=h
  s=int(v[ix]@m.astype(object))+(5040<<72)*h
  assert abs(s)<2**110
  ans.append(s)
 assert p==len(t) and hits==97
 return ans
