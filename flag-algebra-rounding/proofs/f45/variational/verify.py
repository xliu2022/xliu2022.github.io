"""Rebuild the local changes, witness counts, and second-moment repair bounds."""
from pathlib import Path
import argparse,gzip,json,os,sys,subprocess,tempfile
from fractions import Fraction as F
R=Path(__file__).resolve().parent;P=R.parent;O=P/'prior';C=R/'certificates'
def main(threads):
    assert __debug__ and threads>=1
    with tempfile.TemporaryDirectory(prefix='f45-variational-replay-') as wd:
        w=Path(wd);env=dict(os.environ,DOT_SAGE=str(w/'dot-sage'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(threads),PYTHONDONTWRITEBYTECODE='1',PYTHONOPTIMIZE='')
        env.pop('REFINEMENT_TABLE_CACHE',None)
        def run(cmd):return subprocess.run(list(map(str,cmd)),cwd=R,env=env,check=True,stdout=subprocess.PIPE).stdout
        def cc(file,name):
            run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-ftrapv','-I'+str(O/'seed'),file,'-o',w/name]);return w/name
        assert json.loads(run([sys.executable,R/'src/catalog.py',w]))==json.loads((C/'orbits.json').read_text())
        local=cc(R/'src/local.cpp','local')
        assert run([local,O/'source/base45.txt',w/'tables.bin',w/'poly'])==(C/'local-counts.txt').read_bytes()
        run([sys.executable,R/'src/mass_bounds.py',w/'poly',C/'local-counts.txt',w/'mass'])
        assert json.loads((w/'mass').read_text())==json.loads((C/'imbalance.json').read_text())
        run([sys.executable,R/'src/local_audit.py'])
        assert json.loads(run([sys.executable,R/'src/moment_bridge.py']))==json.loads((C/'moment-bridge.json').read_text())
        print('PASS all template root types, quartic inequalities and exact repair constants',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',default=4,type=int)
    main(p.parse_args().threads)
