from profiles import profiles,vectors
from collections import Counter
from pathlib import Path
import subprocess,tempfile
if not __debug__:raise RuntimeError()
here=Path(__file__).resolve().parent
def code(t):return ''.join(format(int(v),'x') for v in t)
def audit():
 with tempfile.TemporaryDirectory()as tmp:
  exe=Path(tmp)/'read'
  subprocess.run(['g++','-std=c++17','-O3','-fopenmp',here/'audit.cpp','-o',exe],check=True)
  got={s:int(h) for s,h in (v.split() for v in subprocess.check_output([exe],text=True).splitlines())}
 target={'N'+code(c+d):1 for c,d in vectors(8)}
 for j in range(1,5):
  for k in 'BSXMT':
   for (f,a),g in profiles(j,'SX' if k=='T' else k).items():
    for c,d in g:target[k+str(j)+code(f+a+c+d)]=1
 print('independent',Counter(k[0]for k in got),'tables',Counter(k[0]for k in target))
 assert got==target, list(set(target.items())^set(got.items()))[:4]
 print('PASS unordered extensions')
if __name__=='__main__':audit()
