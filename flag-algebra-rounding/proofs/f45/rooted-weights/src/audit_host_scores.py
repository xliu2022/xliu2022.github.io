#!/usr/bin/env python3
"""Regenerate ten-host Gram slacks, recover every eight-card from graph6, and compare exact prices."""
from pathlib import Path
import argparse
import os
import subprocess
import tempfile
from exact_bounds import UNIT, U

HERE=Path(__file__).resolve().parents[1]
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census',type=Path)
    parser.add_argument('score_config',type=Path)
    parser.add_argument('--project',type=Path,default=HERE.parent)
    parser.add_argument('--threads',type=int,default=24)
    args=parser.parse_args()
    old=args.project/'prior'
    grams=args.score_config
    census=args.census
    chunks=sorted(census.glob('chunk-*.g6'))
    assert len(chunks)==32 and (U*UNIT).denominator==1
    with tempfile.TemporaryDirectory(prefix='f45-direct-host-audit-') as tmp:
        work=Path(tmp)
        env=os.environ | {'F45_DYADIC_ROWS':str(grams/'lift_rows.txt'),
                          'F45_LIFT_RESULT':str(work/'peaks'),'OMP_NUM_THREADS':str(args.threads),'F45_SLACK_ROWS':tmp,
                          'F45_BOUND_NUMERATOR':str(int(U*UNIT))}
        def run(cmd,**kwargs):
            return subprocess.run(list(map(str,cmd)),env=env,check=True,**kwargs)
        flags=['g++','-O3','-march=native','-std=c++17','-fopenmp','-ftrapv']
        run([*flags,'-I'+str(old/'seed'),args.project/'flags/slack_scan.cpp','-o',work/'old'])
        summary=run([work/'old',census/'map8.bin',census/'nine.tsv',grams/'config',grams/'types6.bin',
                     old/'source/hosts.g6',*chunks],stdout=subprocess.PIPE).stdout
        assert (work/'peaks').read_bytes()==(args.project/'certificates/lifts/ten-maxima.txt').read_bytes()
        assert summary==(args.project/'certificates/slack.tsv').read_bytes()
        run([*flags,HERE/'src/penalty_scan.cpp','-o',work/'scan'])
        run([work/'scan',census,work,work,grams/'lift_rows.txt',work/'prices.tsv',census/'map8.bin'])
        assert (work/'prices.tsv').read_bytes()==(HERE/'certificates/host-minima.tsv').read_bytes()
        print('PASS: reconstructed every host slack and all 540,232,560 eight-cards from graph6.')
