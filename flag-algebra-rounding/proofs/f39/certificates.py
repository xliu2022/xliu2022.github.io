"""Verify the single-four-cycle flags, square factors, and all order-eight rows."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import gzip
import json
import tempfile

from detectors import F, bit, checks, check_detector_bound, gallery, actual_repairs, graphs
from five_parts import check as five_check

HERE=Path(__file__).resolve().parent
from verify import BLOCKS, OLD, LOWER, scores, check_complete_flags, enumerate_products


def run(work,threads):
    checks()
    tight=check_detector_bound()
    assert five_check()['colour_assignments']==15625
    work.mkdir(exist_ok=True,parents=True)
    prod=work/'products.bin'
    check_complete_flags()
    enumerate_products(work,threads,BLOCKS)
    hosts=(OLD/'hosts.g6').read_bytes().splitlines()
    h=gallery(8)
    assert len(h)==len(set(hosts))==12346
    assert (h[:,0]==h[:,6]).all()
    upper=Q(*map(int,json.loads((OLD/'certificates/F39.json').read_text())['upper']))
    edges=json.loads((OLD/'targets.json').read_text())['39']
    assert sum(bit(int(i),int(j)) for i,j in edges) in F
    assert Q(6289542,10**8)<LOWER<upper<Q(6289545,10**8)
    ordinary=dict(objective='ordinary',block_multipliers=[2**32]*len(BLOCKS),
                  multiplier_bits=32,density_multiplier=2**32,square_bits=40,squares=[])
    vals=scores(ordinary,prod,hosts,None,None,collect=True)
    assert max(vals)==upper
    result=dict(ordinary=str(upper),catalogue_6_tight=tight, rows={},host={})
    for name in ['good65','selected-cut']:
        if name.startswith('good'):
            eta=Q(int(name[4:]),100)
            a,b=(1-eta).as_integer_ratio()
            objective=(b**4*h[:,10]-a**4*h[:,0],70*a**4)
            z=json.loads(gzip.decompress((HERE/(name+'.json.gz')).read_bytes()))
        elif name=='selected-cut':
            counts=actual_repairs(graphs(8))
            assert (counts<=3*h[:,4]+h[:,5]).all()
            # g_65=(h_0-(20/7)^4 h_10)/70 and rho=7/250000.
            den=420*(7**4)*250000
            objective=(counts*(den//420)-7*6*(7**4*h[:,0]-20**4*h[:,10]),den)
            z=json.loads((HERE/(name+'.json')).read_text())
        info=scores(z,prod,hosts,None,None,objective_rows=objective)
        value=Q(info['maximum'])
        if name=='good65':
            assert value<-Q(126,10000)
        elif name=='selected-cut':
            assert value<Q(224,10**10)
        result['rows'][name]=str(value)
        result['host'][name]=info['host']
    entrance=Q(7,250000)-Q(result['rows']['selected-cut'])/Q(result['rows']['good65'])
    assert entrance<Q(3,100000)
    result['selected_edit_for_a_above_65']=str(entrance)
    return result

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    p=argparse.ArgumentParser()
    p.add_argument('--save',type=Path)
    p.add_argument('--threads',type=int,default=4)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        r=run(Path(tmp),a.threads)
    print(json.dumps(r,indent=2))
    if a.save:a.save.write_text(json.dumps(r,indent=2)+'\n')
