"""Run both exact verification paths in a fresh temporary directory."""
from pathlib import Path
import argparse,os,subprocess,tempfile
parser=argparse.ArgumentParser()
parser.add_argument('--threads',type=int,default=min(12,os.cpu_count() or 1))
parser.add_argument('names',nargs='*',help='Optional certificate names')
args=parser.parse_args()
if args.threads<1:raise ValueError('threads')
os.environ['OMP_NUM_THREADS']=str(args.threads)
src=Path(__file__).resolve().parent
paths=[src/P for P in args.names] if args.names else sorted(src.glob('*.cert'))
if not paths:raise ValueError('No certificates')
with tempfile.TemporaryDirectory() as tmp:
 def run(*cmd):subprocess.run(cmd,cwd=tmp,check=True)
 for name in ('move','gram','proof','audit'):
    run('g++','-std=c++17','-fopenmp','-march=native','-O3','-UNDEBUG',src/(name+'.cpp'),'-o',name)
    if name=='proof':run('./proof',*paths)
    elif name=='audit':run('./audit','flags.txt',*paths)
    else:run('./'+name)
print('PASS penalty')
