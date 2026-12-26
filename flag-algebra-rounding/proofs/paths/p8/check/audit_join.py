
"""Direct coefficientwise verification of the joint table, without Pareto elimination."""
import json,os
import numpy as np
from math import comb
from itertools import combinations,product
from multiprocessing import get_context
from pathlib import Path
if not __debug__: raise RuntimeError('assertions required')
js=json.loads(Path('joint.json').read_text())
assert js['beta']==[0,2,4,6,8,10,13,16,20,25,30,35,40,50,60,70]
assert js['ts']==[20,25,30,35,40,45,50,55,60,65,70,80,90,100,110,120]
def read(name):
 u=np.loadtxt(name,dtype='i8')
 assert len(u[0])==19 and u.min()>=0 and u.max()<10**7
 return u
ob=read('ob');v0=read('tb0');v2=read('tb2')
def index(M):
 res={};seq=[]
 for k,i,d in M[:,:3].tolist():
  if (k,i)not in res:res[k,i]=1+len(res)
  seq.append((res[k,i],d))
 mat=np.zeros((1+len(res),6,16),dtype='i8');u,v=np.array(seq).T
 mat[u,v]=M[:,3:];assert mat.max()<2*10**6 and (mat[:,:,0]>0).sum()==len(seq)
 return res,mat
A,CA=index(v0);B,CB=index(v2)
groups=sorted(set(ob[:,0]));ix={(k,j):1+i*10+j for i,k in enumerate(groups) for j in range(10)}
def one(i,j,x,y,h):
 direction=1 if (j-i)%9<5 else -1
 d=direction*(j-i)%9
 k=8*(10*d+9)+4*int(d>=2)+2*x+y
 loc=0 if h==9 else 1+direction*(h-i)%9
 return ix.get((k,loc),0)
def rules():
 out=[[],[]];seen0=set();seen2=set()
 for d in range(1,5):
  for p,q in combinations(range(9),2):
   for m in range(64):
    if (m>>5)!=(d!=1) or m%2==((q-p) in (1,8)):continue
    g=(100*d+10*p+q)*64+m
    for x,y,s,t in product(range(2),repeat=4):
     r=((100*d+10*p+q)*10+9)*1024+16*m+8*x+4*y+2*s+t
     for h in range(10):
      a=A.get((g,0),0);b=B.get((r,(h+1)%10),0)
      seen0.add(a);seen2.add(b)
      row=(a,b,one(0,d,x,y,h),one(d,0,y,x,h),one(p,q,s,t,h),one(q,p,t,s,h))
      out[int(h!=9)].append(row)
 assert len(seen0)==1+len(A) and len(seen2)==1+len(B)
 assert sum(map(len,out))==368640
 return [np.array(u,dtype='i8').T.copy() for u in out]
cases=rules()
def audit(j):
 m=np.loadtxt('singles'+str(j),dtype='i8')
 assert m.shape==(16*13,13) and m.min()>=0 and m.max()<10**8
 v=ob[ob[:,1]==j]
 assert np.all(v[:,2:12].sum(1)==36)
 L={g:k for k,g in enumerate(groups)}
 IDs=np.array([L[k] for k in v[:,0]])
 for k,t in enumerate(js['ts']):
  g=m[13*k:13*k+13]
  assert list(g[:,2])==groups and np.all(g[:,0]==j) and np.all(g[:,1]==t)
  p=np.array([t**i*100**(6-i) for i in range(7)],dtype=object)
  # Arbitrary precision checks at every row of the one-error table
  r=(v[:,2:12]*g[IDs,3:]).sum(1)
  assert np.all((r.astype(object)*100**6)>=36*(v[:,12:].astype(object)@p))
  single=np.r_[0,g[:,3:].ravel()]
  def charge(mat):
   m=mat[:,:,j]@p[:6]
   return np.array((m+100**6-1)//100**6,dtype='i8')
  zero,two=map(charge,[CA,CB])
  for kind,(a,b,c,d,e,f) in enumerate(cases):
   A0=zero[a];A2=two[b];A1=single[c]+single[d]+single[e]+single[f]
   ok=np.zeros(len(a),dtype=bool)
   for u,w,vv in js['caps'][j][k][kind]:
    assert min(u,w,vv)>=0 and max(u,w,vv)<10**8
    ok|=(A0<=u)&(A1<=4*w)&(A2<=vv)
   assert ok.all()
if __name__=='__main__':
 with get_context('fork').Pool(min(16,int(os.getenv('OMP_NUM_THREADS','12'))))as p:p.map(audit,range(16))
 print('PASS exact coverage by the stored triples in all',368640*256,'cases')

