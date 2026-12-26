"""Re-evaluate mixed flags and path counts. Requires GCC and NumPy."""
from pathlib import Path
import json,gzip,os,sys,tempfile,subprocess
from fractions import Fraction as Q
import numpy as np
if not __debug__:raise RuntimeError("Run with checks on")
root=Path(__file__).resolve().parent
os.environ.setdefault("OMP_NUM_THREADS","24")
D=2**36
L=Q(80,4161)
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
def check(tmp,tag):
 from fast8 import eight
 bs=gen(tmp)
 sc=eight(tmp,bs,tag)
 (tmp/'all').write_bytes(b''.join(m.to_bytes(16,sys.byteorder,signed=True)for m in sc))
 nine=np.load(root/'nine.npz')['m']
 assert len(nine)==274668 and nine.dtype==np.uint64
 with open(tmp/'input','w')as f:
  for x in nine:print(x,file=f)
  with np.load(str(tag)+'.npz',allow_pickle=False)as t:
   beta=Q(int(t['beta']),D)
   eta=Q(int(t['eta']),1000)if 'eta' in t else Q(0)
   for h in '86':
    ix,X=t['i'+h],t['M'+h]
    assert len(ix)==len(X)and X.dtype==np.int64
    print(*X.shape,file=f)
    for j,v in zip(ix,X):print(j,*v,file=f)
 with open(tmp/'input')as f:subprocess.run([tmp/'nine'],stdin=f,check=True)
 subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-ftrapv',root/'check10.cpp','-o',tmp/'ten'],check=True)
 with open(tmp/'input')as f:
  rows=subprocess.check_output([tmp/'ten',tmp/'coeff.map',tmp/'all',root/'hosts.g6',root/'h6.g6'],stdin=f,text=True)
 print(rows)
 table=[tuple(map(int,s.split()))for s in rows.splitlines()]
 assert sum(a[3]for a in table)==23650063
 assert {tuple(a[:3]) for a in table}=={(0,0,0),(1,2,0),(2,2,0),(2,4,0),(3,2,1),(3,0,0),(3,6,0),(4,0,0)}
 v=max(Q(y,3628800*D**2)-beta*i/45 for i,k,d,c,x,y in table)
 print('r <=',v,'+',beta,'c')
 assert 0<=beta<8
 u=v/(1-beta/8)
 if eta==0:print('upper',u,float(u),'scaled',float(u*8**7/5040),'gap',float(u-L))
 if beta>0:
  lo=(L-v)/beta
  assert lo>0
  print('c min',lo,float(lo),'g max',L/lo-8,float(L/lo-8))
  return 'cycle',v,beta
 if eta>0:
  tau=Q('.24');delta=Q('.0103125')
  w=eta/(1+eta*delta)
  b=w*Q('.1045')
  a=max(Q(y,3628800*D**2)+(w*(32*d+4*(tau-delta)*k)-b*i)/45 for i,k,d,c,x,y in table)
  assert a>0
  print('penalty',a,b,w,'equality gap',float((1+eta*delta)*a-L))
  return 'seed',a,b,w
 assert u==Q(4582218965189466118399607,238007270736630118770278400) and u*8**7/5040<Q('8.064')
 return 'upper',u
def main():
 with tempfile.TemporaryDirectory()as t:
  tmp=Path(t)
  res={}
  for tag in sys.argv[1:] or ['upper','cycle','seed']:
   print('verifying',tag,flush=True)
   goal,*data=check(tmp,root/tag)
   res[goal]=data
 if 'cycle'in res and 'seed'in res:
  v,beta=res['cycle'];a,b,w=res['seed']
  g=L*beta/(L-v)-8
  delta=Q('.0103125')
  def cost(t):return ((a/L-1)*(8+t)+b)/w+delta*t
  m=max(cost(0),cost(g))
  print('E[D+.24z+.0103125H] <=',m,float(m))
  assert v==Q(1170455243100316230151429,66939544894677220904140800)
  assert beta==Q(50852412785,68719476736)
  assert a==Q(1140813622803361697202199,59501817684157529692569600)
  assert b==Q(5016,100495) and w==Q(9600,20099)
  assert 0<g<Q('.173') and 0<m<Q('.05876')
  print('PASS g < .173 and initial cost < .05876')
if __name__=='__main__':main()
