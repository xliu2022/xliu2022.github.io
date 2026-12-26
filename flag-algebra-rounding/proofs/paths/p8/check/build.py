
"""Reduce the labelled extension bounds to non-dominated triples. All arrays are integers."""
import numpy as np
import json,sys,os
from pathlib import Path
from math import ceil
import multiprocessing as mp
if not __debug__: raise RuntimeError('assertions required')
beta=[0,2,4,6,8,10,13,16,20,25,30,35,40,50,60,70]
ts=[20,25,30,35,40,45,50,55,60,65,70,80,90,100,110,120]
def rows(f):
 a=np.loadtxt(f,dtype=np.int64)
 assert a.min()>=0 and a.max()<10**7
 ix,iv=np.unique(a[:,0],return_inverse=True)
 iv=iv.ravel()
 if f=='ob':return {int(k):a[iv==i,1:]for i,k in enumerate(ix)}
 n=6 if f!='tb2' else 5
 b=np.zeros((len(ix),1 if f!='tb2' else 10,n,16),dtype=np.int64)
 b[iv,a[:,1],a[:,2]]=a[:,3:]
 assert np.count_nonzero(b[:,:,:,0])==len(a)
 return ix,b
def info(a,b,x,y,h):
 s=1 if (b-a)%9<=4 else -1
 return ((b-a)*s%9*10+9)*8+4*int((b-a)*s%9!=1)+2*x+y, (h-1-a)*s%9+1 if h else 0
def setup():
 global OB,ZZ,CC,ZIDX,TIDX,X,Y,HH,ix
 OB=rows('ob')
 iz,ZZ=rows('tb0');it,CC=rows('tb2')
 assert len(iz)==892 and len(it)==4797
 Zi={k:i+1 for i,k in enumerate(iz)};Ti={k:i+1 for i,k in enumerate(it)}
 ix={k:(i+1)*10 for i,k in enumerate(OB)}
 def one(a,b,x,y,h):
  p,m=info(a,b,x,y,h);q,n=info(b,a,y,x,h)
  return ix.get(p,0)+m,ix.get(q,0)+n
 out=[]
 seen=[set(),set()]
 for j in range(1,5):
  for a in range(9):
   for b in range(a+1,9):
    k=100*j+10*a+b
    for q in range(16):
     g=k*64+32*(j!=1)+((b-a)not in [1,8])+2*q
     for w in range(16):
      l=(k*10+9)*1024+(g%64)*16+w
      z,tt=Zi.get(g,0),Ti.get(l,0)
      seen[0].add(z);seen[1].add(tt)
      for h in range(10):
       p=one(0,j,w>>3,(w>>2)&1,h);r=one(a,b,(w>>1)&1,w&1,h)
       if z or tt or max(*p,*r)>=10:out.append((z,tt*10+h,*p,*r,int(h>0)))
 assert [len(x)for x in seen]==[893,4798]
 # Sort and deduplicate. The single-edge bounds are averaged in both orientations.
 A=np.array(out,dtype=np.int64)
 A[:,2:6].sort(axis=1)
 ZIDX,TIDX,U,V,S,T,HH=np.unique(A,axis=0).T.copy()
 X=np.array([U,V,S,T])
 assert len(OB)==13 and all(np.all(m[:,1:11].sum(1)==36) for m in OB.values())
 print('joint types',len(HH),flush=True)
 for b in [ZZ,CC]:
  assert b.max()<2000000
 for a in OB.values():assert a[:,11:].max()<2000000
def calc(p,t):
 # Horner's rule with upward rounding, evaluated in 1/10000 units
 v=p[...,-1]
 for i in range(p.shape[-1]-2,-1,-1):v=p[...,i]+(t*v+99)//100
 assert v.max()<100000000
 return v
def frontier(a,b,c):
 # Pareto maximal triples
 i=np.lexsort((-c,-b,-a));f=[]
 for z in i:
  x,y=b[z],c[z]
  if all(x>v or y>w for u,v,w in f):f.append((int(a[z]),int(x),int(y)))
 return f
def part(j):
 out=[]
 Path('singles'+str(j)).write_text('')
 obs=[]
 for k,T in OB.items():
  a=T[T[:,0]==j];obs.append((a[:,1:11],a[:,11:]))
 for t in ts:
  p=np.zeros((len(obs)+1,10),dtype=np.int64)
  for i,(M,Y) in enumerate(obs,1):
   vals=calc(Y,t)
   for h in range(10):p[i,h]=vals[M[:,h]==36].max()
   # Give illegal letters the cost of the largest Bernstein row.
   p[i,0]=max(p[i,0],vals.max())
   # Cover the remaining deficit by raising entries for legal slots.
   r=36*vals-M@p[i]
   for h in range(1,10):
    mh=M[:,h]
    deficit=np.where(mh>0,r,0)
    # A residual with two legal slots can be paid entirely by either.
    if deficit.max()>0:
     a=((deficit+np.maximum(1,mh)-1)//np.maximum(1,mh)).max()
     p[i,h]+=a;r-=mh*a
   assert np.all(M@p[i]>=36*vals)
  with open('singles'+str(j),'a')as fo:
   for k,row in zip(OB,p[1:]):print(j,t,k,*row,file=fo)
  m1=(p.ravel()[X].sum(0)+3)//4
  m2=np.r_[np.zeros(10,dtype='i8'),calc(CC[:,:,:,j],t).ravel()][TIDX]
  m0=np.r_[0,calc(ZZ[:,0,:,j],t)][ZIDX]
  out.append([frontier(m0[HH==k],m1[HH==k],m2[HH==k])for k in (0,1)])
 return out
if __name__=='__main__':
 setup()
 with mp.get_context('fork').Pool(min(16,int(os.getenv('OMP_NUM_THREADS','12'))))as pool:
  out=pool.map(part,range(len(beta)))
 result=dict(beta=beta,ts=ts,caps=out)
 print('total triples',sum(len(a)for b in out for c in b for a in c))
 Path('joint.json').write_text(json.dumps(result,separators=(',',':'))+'\n')

