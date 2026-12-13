"""Rebuild and verify the two sharp certificates and stability."""
import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sage.all import QQ
from scipy import sparse

from interpolate import check_interpolation
from models import decimal_floor, verify_stability
from products import ROOT, BLOCKS, COUNT, check_flag_indices, enumerate_counts
from proportions import check_curvature
from sharp import build_rows, corrected_slacks, read_data, verify_signs


def check_sharp(case, variant, matrices, target, binary):
    folder = ROOT/f'sharp{case}'
    info, bases, field, theta = read_data(folder)
    assert info['case']==case and [b['n'] for b in bases] == [b['n'] for b in BLOCKS]
    coords = info['coordinates']
    info['corrections'] = json.loads((folder/(variant+'.json')).read_bytes())
    assert len(info['corrections'])==len(coords)
    assert all(len(v)<=field.degree() for v in info['corrections'])
    omit = ()
    if variant=='nonempty':
        b, = [b for b,meta in enumerate(BLOCKS) if meta['t']==0]
        assert all(c!=b for c,i,j in coords)
        matrices = list(matrices)
        matrices[b] = sparse.csr_matrix(matrices[b].shape,dtype='i4')
        omit = (b,)
    residual, columns, common, scale = build_rows(folder,info,bases,matrices,target)
    numerator, denominator = corrected_slacks(info,residual,columns,common,scale,field,theta,limit=QQ(1)/2)
    zero, margin, precision = verify_signs(numerator,denominator,info,theta)
    assert margin > (QQ(144)/10**7 if case==75 else QQ(34)/10**7)
    del residual, columns
    independent, divisor = check_interpolation(folder,binary,bases,info,field,theta,COUNT,excluded=omit)
    assert np.all(numerator*divisor == independent*denominator)
    digest = hashlib.sha256((str(denominator)+'\n').encode())
    for row in numerator:
        digest.update((' '.join(str(v) for v in row)+'\n').encode())
    print(f'{case} {variant}: {len(zero)} zero and {COUNT-len(zero)} positive rows',flush=True)
    result = dict(blocks=len(bases)-len(omit),zero=len(zero),positive=COUNT-len(zero),
                  coordinates=len(coords),correction_l1_strictly_below='1/2',
                  positive_margin_floor=decimal_floor(margin,15),sign_precision=precision,
                  interpolation_points=int(3*(field.degree()-1)+1),arithmetic_checks_agree=True,
                  coefficients_sha256=digest.hexdigest())
    if variant=='all':
        result['stability_conditions']=verify_stability(folder,info,bases,field,theta)
        result['stability_conditions']['part_size_estimate']=check_curvature(info,field,theta)
    return result


def run_job(job):
    case,variant = job
    return check_sharp(case,variant,matrices,targets[case],binary)


def verify(threads,jobs):
    global matrices,targets,binary
    check_flag_indices(BLOCKS)
    with TemporaryDirectory(prefix='edge-table4-') as directory:
        work = Path(directory)
        matrices, targets, nnz = enumerate_counts(work,BLOCKS,threads)
        binary = work/'counts.bin'
        tasks = [(k,v) for k in (77,75) for v in ('all','nonempty')]
        with ProcessPoolExecutor(jobs,mp_context=get_context('fork')) as pool:
            result = dict(zip(tasks,pool.map(run_job,tasks)))
    output = dict(order=8,hosts=COUNT,labelled_graphs=2**28,relabelled_hosts=COUNT*40320,
                  recounted_nonzero_products=nnz,sharp={})
    for case in (75,77):
        all_blocks = result[case,'all']
        nonempty = result[case,'nonempty']
        assert all_blocks['zero']==nonempty['zero']
        output['sharp'][case]=dict(stability=all_blocks.pop('stability_conditions'),
                                   all_types=all_blocks,positive_types=nonempty)
    return output


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O; the verifier uses assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=min(40,os.cpu_count() or 1))
    parser.add_argument('--jobs',type=int,default=6)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    if min(args.threads,args.jobs)<1:
        parser.error('threads and jobs must be positive')
    result=json.dumps(verify(args.threads,args.jobs),ensure_ascii=False,indent=2)+'\n'
    if args.output:
        args.output.write_text(result)
    print(result,end='')
