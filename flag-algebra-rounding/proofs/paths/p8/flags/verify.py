"""Re-evaluate mixed flags and path counts. Requires GCC and NumPy."""
from pathlib import Path
import json,gzip,os,sys,tempfile,subprocess
from fractions import Fraction as Q
import numpy as np
if not __debug__:raise RuntimeError("Run with checks on")
root=Path(__file__).resolve().parent
os.environ.setdefault("OMP_NUM_THREADS","24")
D=2**36
L=Q(5040,597871)
def gen(tmp):
 blocks=json.load(gzip.open(root/'all_flags.json.gz','rt'))
 assert len(blocks)==170
 with (tmp/'spec').open('w') as fo:
  print(len(blocks),file=fo)
  for b in blocks:print(b['t'],b['root'],b['n'],len(b['flag']),*b['flag'],file=fo)
 for compiler,source,exe in [('g++','enumerate.cpp','eight'),('gcc','nine.c','nine')]:
  subprocess.run([compiler,'-O3','-march=native','-fopenmp','-ftrapv',root/source,'-o',tmp/exe],check=True)
 subprocess.run([tmp/'eight',tmp/'spec',root/'hosts.g6',tmp/'coeff'],check=True)
 return blocks
from fast8 import eight
def verify(tmp,blocks,tag):
 val=eight(tmp,blocks,tag)
 data=json.load(gzip.open(str(tag)+'.json.gz','rt'))
 assert len(data['hosts'])==274668
 with (tmp/'spec9').open('w') as fo:
  for z in val:print(*divmod(z,2**60),file=fo)
  for g in data['hosts']:print(g,file=fo)
  for t in (1,3,5,7):
   rr=[r for r in data['roots']if r[0]==t]
   print(t,len(rr),file=fo)
   for _,g,idx,f in rr:
    w=len(f[0]) if f else 0
    assert len(idx)==len(f)
    print(g,len(f),w,file=fo)
    for j,v in zip(idx,f):
     assert len(v)==w
     print(j,*v,file=fo)
 with (tmp/'spec9').open('rb')as fo:
  nums=subprocess.check_output([tmp/'nine',tmp/'coeff.map',tmp/'all'],stdin=fo)
 a,b,d,ia,ib=map(int,nums.split())
 assert d==362880*D**2
 subprocess.run(['g++','-O3','-std=c++17','-fopenmp','-ftrapv',root/'literal.cpp','-o',tmp/'literal'],check=True)
 with (tmp/'spec9').open('rb') as fo:
  subprocess.run([tmp/'literal',tmp/'coeff.map',tmp/'all',str(ia)],stdin=fo,check=True)
 from four import indices
 ids=indices(tuple(data['hosts']))
 raw=(tmp/'all').read_bytes()
 assert len(raw)==16*274668
 at=lambda i:int.from_bytes(raw[i*16:i*16+16],sys.byteorder,signed=True)
 assert at(ia)==a and at(ib)==b
 sl=[Q(a-at(i),d) for i in ids]
 assert all(x>=0 for x in sl)
 print('order 9 toggle indices',ids,'slacks',sl,'min',float(min(sl)))
 v=Q(a,d);beta=Q(b-a,d)
 assert b>a
 lo=(L-v)/beta
 print('tag',tag,'noncycle and C9 indices',ia,ib)
 print('A =',v, 'approx',float(v))
 print('B =',beta,'approx',float(beta))
 print('conditional lower C9',lo,'approx',float(lo),'fraction of recursive C9',float(lo/Q(362880,9**9-9)))
 return v,beta,lo
if __name__=='__main__':
 with tempfile.TemporaryDirectory()as d:
  q=Path(d);bs=gen(q)
  a,b,x=verify(q,bs,root/'close')
  assert 0<a<L and 0<b<9 and x>Q('.00091834')
  assert a/(1-b/9)*9**8/40320<Q('.009')+9
  print('g max',float(L/x-9),'u max',float(1-9*x/L))
  print("A,B",a,b)
  assert L/x-9<Q('.17952')
  print('PASS g lower C9 threshold')
  a,b,x=verify(q,bs,root/"spare")
  assert 0<a<L and 0<b<9 and x>Q(".00091879") and L/x-9<Q(".1751")
  print("PASS alternative g bound",float(L/x-9))
