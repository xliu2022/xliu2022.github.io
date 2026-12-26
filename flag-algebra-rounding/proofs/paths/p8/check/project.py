
"""Offline verification of the joint projection and of both interval arguments."""
import tempfile,subprocess,sys,os,json
from fractions import Fraction as Q
from math import isqrt,ceil
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
root=Path(__file__).resolve().parent
def run(*args,**kw):
 print('+',*args,flush=True)
 subprocess.run(args,check=True,**kw)
def weights(dst,B):
 with open(dst,'w')as file:
  for m in range(7):
   for v in range(m,m*m+1):
    a=isqrt((9*v-m*m)*10**12)+1
    assert a*a>=(9*v-m*m)*10**12
    row=[ceil(10000*(1+Q(x*a,300000000*m))**m)if m else 10000 for x in B]
    print(m,v,*row,file=file)
def project():
 original=(root/'joint.json').read_bytes()
 j=json.loads(original)
 with tempfile.TemporaryDirectory()as tmp:
  dst=Path(tmp)
  os.chdir(tmp)
  try:
   for name in ['mat','reverse','one','two','audit','domain']:
    run('g++','-O3','-std=c++17','-march=native','-fopenmp','-ftrapv','-fsanitize=undefined','-fno-sanitize-recover=undefined',root/(name+'.cpp'),'-o',dst/name)
   weights('weights',j['beta'])
   for mode,n in enumerate([29902,1607,563098]):
    f='mat9'+str(mode)
    run(dst/'mat','9',str(mode),f)
    assert Path(f).stat().st_size==n*24
    run(dst/'reverse',str(mode),f)
    with open('weights','rb')as fi,open('ob'if mode==1 else 'tb'+str(mode),'wb')as fo:
     if mode==1:run(dst/'one',stdin=fi,stdout=fo)
     else:run(dst/'two',str(mode),stdin=fi,stdout=fo)
   with open('weights','rb')as fi:run(dst/'audit',stdin=fi)
   run(sys.executable,'-B',root/'build.py')
   assert Path('joint.json').read_bytes()==original
   run(sys.executable,'-B',root/'audit_join.py')
   with open('input','w')as fp:
    print(*j['beta'],file=fp);print(*j['ts'],file=fp)
    for u in j['caps']:
     for v in u:
      for rows in v:
       print(len(rows),file=fp)
       for row in rows:print(*row,file=fp)
   with open('input','rb')as fi:run(dst/'domain',stdin=fi)
  finally:
   os.chdir(root)
 run(sys.executable,'-B',root/'another.py')
 print('PASS joint projection and both box proofs')
if __name__=='__main__':project()

