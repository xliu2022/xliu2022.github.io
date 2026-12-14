"""Certify a union of (cross-error, mass variance) rectangles and its global consequence."""
import argparse,json
from fractions import Fraction as Q
from pathlib import Path
from math import ceil
from joint import gain,root_margins,take
from root_polynomials import upper_sqrt
ROOT=Path(__file__).resolve().parents[1];C=ROOT/'certificates'
def checks(o):
    tau=o['total_ppm'];end=0;minimum=5
    for row in o['bands']:
        lo,hi,e,m=[row[k] for k in ('lo','hi','e','m')]
        assert lo==end and lo<hi<=tau and e>=tau-lo and m>=hi;end=hi
        prior=None
        for z in row['roots']:
            delta=z['delta'];assert z.get('root_m',m)>=m and z['range']==[0,30240] and z['unresolved']==0
            # Near types are unique at these radii; the four disagreeing coordinates and mass shift are projected.
            assert 2*Q(delta,10**6)+2*upper_sqrt(Q(2*m,10**6))+upper_sqrt(Q(12*m,5*10**6))<Q(2,5)
            u,j=root_margins(e,m,prior)
            assert z['U_ppm']>=u and z['J_ppm']>=j
            prior=delta
        assert prior
        actual=gain(e,m,prior,lo);assert Q(row['net'])==actual>0;minimum=min(minimum,actual)
    assert end==tau
    ell=Q(480,11111);fol=ROOT/'source/previous/seed26';model=json.loads((fol/'model.json').read_text());score=json.loads((fol/'verified.json').read_text())
    m,r,t=Q(model['m']),Q(model['rho']),Q(score['maximum'])
    anchored=(m*ell+t)/(m+Q(tau,10**6)-r)
    upper=anchored
    if (C/'joint-hosts.json').is_file():
        joint=json.loads((C/'joint-hosts.json').read_text());weights=json.loads((C/'joint-weights.json').read_text())
        from hashlib import sha256
        assert joint['weight_file_sha256']==sha256(json.dumps(weights,sort_keys=True).encode()).hexdigest()
        assert Q(joint['tau'])==Q(weights['tau_ppm'],10**6) and joint['host_count']==12346
        if Q(joint['tau'])<=Q(tau,10**6):upper=min(anchored,max(ell,Q(joint['upper'])))
    direct=Q(json.loads((ROOT/'source/previous/density26/verified.json').read_text())['upper'])
    return dict(tau=str(Q(tau,10**6)),anchored_upper=str(anchored),min_normalized_joint_margin=str(minimum),lower=str(ell),upper=str(upper),gap=str(upper-ell),prior_upper=str(direct),prior_gap=str(direct-ell),seed=str(Q(score['seed'])))
