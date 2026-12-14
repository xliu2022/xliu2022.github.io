#!/usr/bin/env python3
"""Rebuild the integer enumerations and all bounds. Historical host decks are optional inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'src'))
from prepare import template, prepare
from landmark_input import main as detector_table
import marker_prices as mp
import exact_bounds as ex
import independent

def report(work,threads,full,second):
    vendor=HERE/'vendor'
    for name,h in json.loads((vendor/'source.json').read_text())['sha256'].items():
        assert hashlib.sha256((vendor/name).read_bytes()).hexdigest()==h,name
    env=os.environ | {'OMP_NUM_THREADS':str(threads),'OPENBLAS_NUM_THREADS':'1'}
    def compiled(path,name,cpp):
        exe=work/name
        args=['c++','-std=c++17'] if cpp else ['cc','-std=c11']
        subprocess.run([*args,'-O3','-march=native','-fopenmp','-ftrapv',path,'-o',exe],check=True)
        return exe
    def run(cmd,cwd=None):
        subprocess.run(list(map(str,cmd)),cwd=cwd,env=env,check=True)
    def original():
        for source in ['verify_D_full_orbits_exact','verify_L2_gershgorin_exact']:
            run([compiled(vendor/'scripts'/f'{source}.c',source,False)],vendor)
    def host_scan():
        if full:
            out=work/'minima.tsv'
            run([compiled(HERE/'src/penalty_scan.cpp','scan',True),*full,out])
            assert out.read_bytes()==(HERE/'certificates/host-minima.tsv').read_bytes()
        return ex.penalties(HERE/'certificates/host-minima.tsv')
    B=template()
    family=json.loads((HERE/'certificates/detector-edges.json').read_text())
    gen=json.loads((vendor/'certs/D_full_WE6_exact_cert.json').read_text())
    inp=work/'B.txt';lookup=work/'lookup';prepare(inp);detector_table(lookup)
    words=work/'reps';words.write_text(''.join(f'{s}\n' for s,w,n in gen['orbits']))
    def cap():
        file=work/'cap.tsv'
        run([compiled(HERE/'src/witness_fraction.cpp','cap',True),inp,lookup,words,file])
        rows=[list(map(int,l.split())) for l in file.read_text().splitlines()]
        assert [r[0] for r in rows]==[r[0] for r in gen['orbits']]
        assert sum(n for s,w,n in gen['orbits'])==2**27
        assert min(r[2] for r in rows if r[1])==960
        assert sum(n for (_,w,n),r in zip(gen['orbits'],rows) if not r[1])==56
        theta,mask=max((F(m,n),s) for s,d,n,m,pos in rows if n)
        assert theta==ex.THETA
        if second:independent.fractions(B,family,rows)
        return dict(orbit_count=len(rows),all_codes=2**27,canonical_or_external=56,min_witnesses=960,
                    max_fraction=theta,attaining_word=mask,counts_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    def charges(q):
        labels,porb,entries=mp.build(B,family)
        tab,sorb=mp.single_roles(family)
        prices=json.loads((HERE/'certificates/marker-charges.json').read_text())
        tab.tofile(work/'root-lut')
        run([compiled(HERE/'src/root_charges.cpp','roots',True),inp,work/'root-lut',len(sorb),work/'root-counts'])
        counts=np.fromfile(work/'root-counts',dtype='<i2').reshape(32768,len(sorb))
        if second:
            independent.root_prices(B,mp.MARKS,tab,prices['Y'],counts)
            independent.pair_prices(B,mp.MARKS,labels,porb,entries,family,prices['X'])
        m=ex.check_markers(labels,porb,entries,sorb,counts,prices,q)
        return m,ex.coarse_match(B,labels)
    # Compilations and checks use distinct output files.
    with ThreadPoolExecutor(max_workers=3) as executor:
        upstream=executor.submit(original)
        corner=executor.submit(cap)
        hosts=host_scan()
        marked,coarse=charges(hosts[0]['global_q'])
        table=ex.paired_witnesses(B,lookup.read_bytes(),gen['generators'])
        cube=corner.result()
        upstream.result()
    loss,rad=ex.loss_bound()
    weight_witness=json.loads((HERE/'certificates/mass-repricing.json').read_text())
    old_weights=json.loads(gzip.decompress((HERE/'certificates/previous-masses45.json.gz').read_bytes()))
    assert old_weights['grams'].count(weight_witness['gram'])==1 and F(old_weights['c'])==F(1,100000)
    obj=dict(lower=ex.L,upper=ex.U,penalties=hosts,marked_core=marked,probe=cube,
             witnesses=table,three_fixed=ex.triple_bound(),density_loss=loss,concavity=rad,
             bulk_recovery=ex.basin(hosts,loss,[table['thirteen_missing'],table['thirteen_extra']]),
             examples=coarse,maximum_mass_increment_witness=ex.mass_witness(
                 weight_witness,gen['generators']))
    return json.loads(json.dumps(obj,default=str))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=24)
    parser.add_argument('--rescan-hosts',nargs=4,metavar=('GRAPH6_DIR','GAPS_DIR','DECK_DIR','LIFTS_TXT'))
    parser.add_argument('--independent',action='store_true')
    parser.add_argument('--write-results',type=Path)
    args=parser.parse_args()
    if not __debug__ or args.threads<1:raise ValueError('Use an ordinary Python interpreter with assertions enabled.')
    with tempfile.TemporaryDirectory(prefix='f45-rooted-check-') as d:
        obj=report(Path(d),args.threads,args.rescan_hosts,args.independent)
    if args.write_results:args.write_results.write_text(json.dumps(obj,indent=2)+'\n')
    else:assert obj==json.loads((HERE/'certificates/results.json').read_text())
    print('PASS: marked core, conditional recovery, weights, absorption, and rooted bounds.')
