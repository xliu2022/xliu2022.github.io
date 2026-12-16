"""Regenerate all coefficients, using a complete 8-vertex census."""
import json, gzip, os, subprocess, tempfile,sys
from pathlib import Path
import numpy as np
from fractions import Fraction as Q
from itertools import combinations as C
from math import lcm
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parent
def bit(i,j):return 1<<((max(i,j)*(max(i,j)-1))//2+min(i,j))
def gen(tmp):
 blocks=json.load(gzip.open(root/'all_flags.json.gz','rt'))
 assert len(blocks)==170
 with (tmp/'spec').open('w') as fo:
  print(len(blocks),file=fo)
  for b in blocks: print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=fo)
 mask=sum(bit(int(i),int(j)) for i,j in '01 02 03 12 13 45'.split())
 (tmp/'spec.targets').write_text(str(mask)+'\n')
 subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',root/'enumerate.cpp','-o',tmp/'count'],check=True)
 subprocess.run([tmp/'count',tmp/'spec',root/'hosts.g6',tmp/'coeff'],check=True,env=dict(os.environ,OMP_NUM_THREADS=sys.argv[1] if len(sys.argv)>1 else '24'))
 return blocks
def profile():
 H=np.array([sum(1<<i for i in range(28) if (row[1+i//6]-63)&(32>>(i%6))) for row in (root/'hosts.g6').read_bytes().splitlines()],dtype='i8')
 def adj(i,j):return (H&bit(i,j))>0
 stats=np.zeros((3,len(H)),dtype='i8')
 for a in C(range(8),3):
  rem=sorted(set(range(8))-set(a))
  for b in C(rem,3):
   if a>b:continue
   u,v=sorted(set(rem)-set(b))
   ok=np.all([adj(i,j) for t in (a,b) for i,j in C(t,2)],axis=0)&~np.any([adj(i,j) for i in a for j in b],axis=0)
   sign=lambda h:np.sign(sum(adj(h,j) for j in a)-sum(adj(h,j) for j in b))
   p=sign(u)*sign(v)
   stats[0]+=ok
   stats[1]+=ok*p
   stats[2]+=ok*(1-p)*adj(u,v)
 return stats
def verify(tmp,blocks):
 z=np.load(root/'seed.npz',allow_pickle=False)
 rho,w,m=Q(int(z['rho']),10**6),Q(int(z['w']),1000),Q(int(z['m']),2**40)
 assert m>0
 print('rho, w, multiplier:',rho,w,m)
 v=[]
 for i,b in enumerate(blocks):
  f=z[f'F{i}']
  assert f.ndim==2 and f.shape[0]==b['n'] and f.dtype==np.int64
  G=f.astype(object)@f.astype(object).T
  v.append(G[np.tril_indices(b['n'])])
 v=np.concatenate(v)
 terms=np.memmap(tmp/'coeff',mode='r',dtype='u4')
 hits=[];sums=[];p=0
 for i in range(12346):
  n=int(terms[p]);hits.append(int(terms[p+1]));p+=2
  t=terms[p:p+2*n].reshape(-1,2);p+=2*n
  sums.append(int(v[t[:,0]]@t[:,1].astype(object)))
 assert p==len(terms)
 A,B,C0=profile()
 U=40320<<80
 vals=[Q(g,U)+m*(Q(k,28)-Q(125,576))+Q(100,280)*(Q(int(c),4)+w*Q(int(b),4)-rho*int(a)) for g,k,a,b,c in zip(sums,hits,A,B,C0)]
 hi=max(vals)
 print('Max coefficient',hi,'at',vals.index(hi),'approx',float(hi),'nonnegative',sum(x>=0 for x in vals))
 assert hi < -Q(1,10**9) and m<10
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as td:
  path=Path(td)
  verify(path,gen(path))
