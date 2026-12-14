#!/usr/bin/env python3
"""Reconstruct the new finite checks and verify the proof constants in exact arithmetic."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
import bounds

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--threads',type=int,default=32)
    args=p.parse_args()
    if not __debug__ or args.threads<1:raise ValueError('Assertions and a positive thread count are required.')
    cert=ROOT/'certificates'
    with tempfile.TemporaryDirectory(prefix='f45-weight-check-') as folder:
        work=Path(folder)
        env=os.environ|{'OMP_NUM_THREADS':str(args.threads),'OPENBLAS_NUM_THREADS':'1','DOT_SAGE':str(work/'sage')}
        def run(argv):
            subprocess.run([str(t) for t in argv],check=True,env=env)
        def cpp(name,*arguments):
            exe=work/name
            run(['c++','-O3','-std=c++17','-march=native','-fopenmp','-ftrapv',ROOT/'src'/f'{name}.cpp','-o',exe])
            run([exe,*arguments])
        lut=work/'lut';lut.write_bytes(bounds.lookup())
        base=cert/'base45.txt'
        cpp('landmark_counts',base,lut,work/'marks')
        assert (work/'marks').read_bytes()==(cert/'transversals.tsv').read_bytes()
        cpp('check_transversals',base,lut,work/'marks')
        cpp('occupancy',base,lut,work/'occupancy.tsv')
        assert (work/'occupancy.tsv').read_bytes()==(cert/'occupancy.tsv').read_bytes()
        cpp('marked_embeddings',base)
        actual=json.loads(json.dumps(bounds.run(),default=str))
        assert actual==json.loads((cert/'bounds.json').read_text())
        run([sys.executable,ROOT/'src/verify_simplex.py','--out',work/'simplex.json'])
        assert json.loads((work/'simplex.json').read_text())==json.loads((cert/'simplex-audit.json').read_text())
    print('PASS exact entropy, two component cuts, full weight simplex, two joint selections, and original-core recovery.')
if __name__=='__main__':main()
