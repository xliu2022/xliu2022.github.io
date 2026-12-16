"""Second, direct coefficient evaluator for the F48 partition certificate."""
import sys,gzip,json,subprocess,tempfile,os
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp)
 z=np.load(root/'seed.npz')
 assert (int(z['m']),int(z['w']),int(z['rho']))==(851566482479,180,750)
 blocks=json.load(gzip.open(root/'all_flags.json.gz','rt'))
 with (p/'table').open('w') as out:
  print(len(blocks),file=out)
  for i,b in enumerate(blocks):
   f=z['F'+str(i)]
   assert f.shape[0]==b['n'] and f.dtype==np.int64
   print(b['t'],b['root'],b['n'],*b['flag'],f.shape[1],file=out)
   np.savetxt(out,f,fmt='%d')
 subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',root/'audit.cpp','-o',p/'audit'],check=True)
 data=subprocess.check_output([p/'audit',p/'table',root/'hosts.g6'],env=dict(os.environ,OMP_NUM_THREADS=sys.argv[1] if len(sys.argv)>1 else '24'))
 seen=set();num=0;vals=[]
 for line in data.splitlines():
  key,aut,t,r,c,e,g=map(int,line.split())
  assert key not in seen and aut>0 and 40320%aut==0
  num+=40320//aut;seen.add(key)
  v=Q(100,40320)*(Q(e,4)+Q(9*c,200)-Q(3*r,4000))+Q(851566482479,2**40)*(Q(90*t,40320)-Q(125,576))+Q(g,40320<<80)
  vals.append(v)
 assert len(seen)==12346 and num==2**28
 print('Independent integer replay',len(seen),num,'max',max(vals),'index',vals.index(max(vals)))
 assert max(vals)<-Q(1,10**9)
