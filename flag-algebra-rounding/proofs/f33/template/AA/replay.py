"""Portable replay of the mean AA defect theorem. No numerical SDP solver is needed."""
import hashlib, os, sys, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
if not __debug__:raise SystemExit('Please run without -O')
base=Path(__file__).resolve().parent
for line in (base/'SHA256SUMS').read_text().splitlines():
 h,name=line.split('  ',1)
 assert hashlib.sha256((base/name).read_bytes()).hexdigest()==h,name
print('PASS file integrity',flush=True)
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
env.pop('PYTHONOPTIMIZE',None)
def run(cmd):
 args=cmd.split()
 path=base/args[0]
 proc=subprocess.run([sys.executable,'-Bu',path.name,*args[1:]],cwd=path.parent,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 if proc.returncode:raise RuntimeError(cmd+'\n'+proc.stdout)
 print(cmd+'\n'+proc.stdout,flush=True)
jobs=['triple_check.py','roles.py','paw.py']
for e in [0,1]:
 for z,k,b,g,t in [(0,1,'.32','.32','.0759'),(0,3,'0','0','.068')]+[(z,2,'0',g,t) for z in (0,1) for g,t in [('-.15','.066'),('-.395','.0692')]]:
  jobs.append(f'net.py .005 {z} {e} {k} {b} {g} {t}')
with ThreadPoolExecutor(max_workers=min(12,os.cpu_count() or 1)) as pool:
 list(pool.map(run,jobs))
print('PASS F33 mean defect theorem',flush=True)
jobs=['wide/triple_check.py','wide/roles.py','wide/paw.py','wide/zerocol.py']
for e in [0,1]:
 for z,k,b,g,t in [(0,1,'.29','.8','.07595'),(0,3,'.4','.4','.068')]+[(z,2,'.4',g,t) for z in (0,1) for g,t in [('-.10','.066'),('-.36','.069')]]:
  jobs.append(f'wide/widen.py .02 {z} {e} {k} {b} {g} {t} 3.5')
with ThreadPoolExecutor(max_workers=min(12,os.cpu_count() or 1)) as pool:
 list(pool.map(run,jobs))
print('PASS wide window, no e constraint',flush=True)
if '--prior' in sys.argv:
 with ThreadPoolExecutor(max_workers=3) as pool:
  list(pool.map(run,['previous/'+p+'.py' for p in ['weighted/weighted','base/direct','base/verify','precision','triple_check','localpair','rootbound']]))
 print('PASS prior inputs and local estimates',flush=True)
