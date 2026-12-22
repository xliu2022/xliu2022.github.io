from fractions import Fraction as F
import argparse,json,os,subprocess as sp,sys,time,tempfile
from pathlib import Path
from itertools import combinations
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'global'))
import terms,marked
labels=list(marked.spec)
if not __debug__: raise RuntimeError('Please enable assertions')
py=(sys.executable,'-B')
start=time.monotonic()
def run(*cmd,wd=None,stdin=None):
 print('+',' '.join(map(str,cmd)),flush=True)
 r=sp.run(cmd,cwd=wd or root,text=True,input=stdin,check=True,stdout=sp.PIPE if stdin else None)
 if stdin:
    print(r.stdout,flush=True)
    for name in [*terms.parameters,*labels]:assert r.stdout.count('certs/'+name+'.cert ')==1
 print('elapsed %.2fs'%(time.monotonic()-start),flush=True)
def new8():
 a,b=terms.inputs()
 for label in labels:
    c,d=marked.inputs(label);a+=c;b+=d
 with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    def build(name,src):
        out=tmp/name
        cc=['gcc','-std=c11'] if src.endswith('.c') else ['g++','-std=c++17']
        run(*cc,'-O3','-UNDEBUG','-fopenmp','-march=native',root/src,'-o',out,wd=tmp)
        return out
    path=tmp/'all8'
    run(build('enum','old/previous/enumerate.cpp'),path,wd=tmp)
    assert path.stat().st_size==5704357*8 and (tmp/'all8.raw').stat().st_size==12050826*8
    run(build('check','global/check.cpp'),path,wd=root/'global',stdin=a)
    run(build('families','old/global/audit/families8.c'),'--dump',wd=tmp)
    run(build('orbit','old/global/audit/orbit8.c'),'L',wd=tmp)
    assert (tmp/'L.unq').stat().st_size==5704357*8
    run(build('audit','global/audit.c'),tmp/'L.unq',wd=root/'global',stdin=b)
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--jobs',type=int,default=min(48,os.cpu_count() or 1))
 parser.add_argument('--only',choices=['eight'],default='eight')
 args=parser.parse_args()
 assert args.jobs>0
 os.environ.update(OMP_NUM_THREADS=str(args.jobs),OMP_DYNAMIC='FALSE',OMP_STACKSIZE='16M')
 new8()
 print('PASS all four eight-vertex inequalities',flush=True)
