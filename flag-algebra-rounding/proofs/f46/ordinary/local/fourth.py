from tri import *
from itertools import product
import numpy as np
def r4(x):
 out={}
 for p in x:
  for v in range(28):
   y=p+(v,)
   k=tuple(len(set.intersection(*(set(V[i]) for i in ss)))for j in (2,3,4)for ss in C(y,j))
   out[k]=y
 return list(out.values())
def run():
 rows=r4(reps().values())
 Y=np.array([s+u for s in rows for u in product(range(28),repeat=2)])
 M0=np.array(M,dtype=np.int32)
 H=sum(M0[Y[:,i],Y[:,j]]<<k for k,(i,j)in enumerate(edges))
 U=sum((Y[:,i]==Y[:,j]).astype(np.int32)<<k for k,(i,j)in enumerate(edges))
 mm,Z=np.unique(U,return_inverse=True);Z=Z.ravel()
 T=np.zeros((len(mm),32768),np.int32)
 for j,m in enumerate(mm):
    t=np.arange(32768)
    T[j]=np.isin(t&~m,np.array(valid)&~m)
 O=np.zeros((64,len(rows)),np.int32)
 for k in range(64):O[k]=((U&k==0)*T[Z,H^k]).reshape(len(rows),-1).sum(1)
 B1=B2=0
 for k in range(64):
    if (k&4 and k&8):B1=max(B1,int(O[k].max()))
    if (k&(4+16+32)).bit_count()>=2:B2=max(B2,int((O[0]+O[k]).max()))
 print(len(rows),B1,B2,B1/784,B2/784)
 return B1,B2
if __name__=="__main__":assert run()==(165,186)
