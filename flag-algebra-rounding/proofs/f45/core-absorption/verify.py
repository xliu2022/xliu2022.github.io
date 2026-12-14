#!/usr/bin/env python3
"""Replay the core repair and absorption certificates using C++ and Python integers."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'src'))
import exact
import prepare
import landmark_input


def ints(path):
    return [list(map(int, line.split())) for line in path.read_text().splitlines()]


def restore_splits(roots, dest):
    with gzip.open(HERE/'certificates/edge-splits.tsv.gz','rt') as f:
        den = int(next(f))
        edges = {}
        for line in f:
            a,b,n=map(int,line.split())
            assert a<b and 0<=n<=den and (a,b) not in edges
            edges[a,b]=n
    used=set()
    with dest.open('w') as f:
        print(den,file=f)
        for i,row in enumerate(roots):
            endpoints=row[5::3]
            assert len(endpoints)==27
            nums=[]
            for j in endpoints:
                pair=tuple(sorted((i,j)))
                used.add(pair)
                t=edges[pair]
                nums.append(t if i<j else den-t)
            print(row[0],*nums,file=f)
    assert len(used)==len(edges)==49807 and den==4096


def main(work, output, threads):
    if not __debug__ or threads<1:
        raise ValueError("Run the verifier with assertions enabled and at least one thread.")
    def run(cmd,cwd=None):
        subprocess.run(list(map(str,cmd)),cwd=cwd,check=True,
                       env={**os.environ,'OMP_NUM_THREADS':str(threads)})
    for rel,hexdigest in json.loads((HERE/'vendor/source.json').read_text())['sha256'].items():
        assert hashlib.sha256((HERE/'vendor'/rel).read_bytes()).hexdigest()==hexdigest
    run(['cc','-O3','-march=native','-fopenmp',HERE/'vendor/scripts/verify_D_full_orbits_exact.c','-o',work/'upstream'])
    run([work/'upstream'],HERE/'vendor')
    for name in ['roots','weighted','landmarks','near_pairs','audit']:
        run(['c++','-std=c++17','-O3','-march=native','-fopenmp',HERE/'src'/f'{name}.cpp','-o',work/name])
    inp=work/'template.in'
    prepare.prepare(inp)
    orbitdata=json.loads((HERE/'vendor/certs/D_full_WE6_exact_cert.json').read_text())
    exact.code_distance_and_orbits(orbitdata['generators'])
    lookup=work/'lookup.bin'
    landmark_input.main(lookup)
    run([work/'roots',inp,work/'roots.tsv'])
    roots=ints(work/'roots.tsv')
    restore_splits(roots,work/'splits.tsv')
    run([work/'weighted',inp,work/'roots.tsv',work/'splits.tsv',work/'weighted.tsv'])
    run([work/'audit',inp,work/'splits.tsv',work/'weighted.tsv'])
    run([work/'landmarks',inp,lookup,work/'roots.tsv',work/'15.tsv',work/'27.tsv'])
    run([work/'near_pairs',inp,lookup,work/'broad.txt'])
    run([work/'near_pairs',inp,lookup,work/'kept.txt','kept'])
    broad=(work/'broad.txt').read_text().splitlines();kept=(work/'kept.txt').read_text().splitlines()
    assert broad[0]=='codes 672 one 628 tied 2 ordinary_ties 2'
    assert broad[-1]=='rules_with_unwitnessed_pair 3 unwitnessed_pairs 4 smallest_positive 1'
    assert kept[0]=='codes 54 one 10 tied 0 ordinary_ties 0'
    assert kept[-1]=='rules_with_unwitnessed_pair 0 unwitnessed_pairs 0 smallest_positive 1'
    pairs=[tuple(map(int,x.split()[1:])) for x in kept[1:-1]]
    assert len(pairs)==405
    diffs,hits=exact.mass_differences()
    report=dict(cube_corners=sum(row[2] for row in roots),orbits=len(roots),
                undirected_orbit_pairs=49807, distance_between_types=[10,16],
                shapes=exact.rooted_shapes(),standard_weight_coefficients=diffs,
                root_gains=exact.root_gains(ints(work/'weighted.tsv'),diffs),
                core=exact.core_constants(),landmarks=exact.landmarks(ints(work/'15.tsv'),ints(work/'27.tsv')),
                retained_pair_witness_minima=[min(z for i,j,z in pairs if j<27),min(z for i,j,z in pairs if j==27),min(z for i,j,z in pairs if j==28)],
                full_marker_bridge=exact.full_marker_bridge(lookup.read_bytes()),
                coarse_partition_example=exact.obstruction(hits))
    detector_degrees=[[sum(i in edge for edge in es) for i in range(6)]
                      for es in json.loads((HERE/'certificates/detector-edges.json').read_text()).values()]
    report['external_types']=exact.external_vertices(report['landmarks']['exceptional_mass'],detector_degrees)
    assert report['cube_corners']==2**27 and report['orbits']==5486
    if output:
        output.write_text(json.dumps(report,indent=2)+'\n')
    else:
        assert report==json.loads((HERE/'certificates/results.json').read_text())
    print('PASS: exhaustive root gains, mass perturbations, landmark witnesses, core and absorption constants.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=min(32,os.cpu_count() or 1))
    parser.add_argument('--write-results',type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='f45-core-replay-') as tmp:
        main(Path(tmp),args.write_results,args.threads)
