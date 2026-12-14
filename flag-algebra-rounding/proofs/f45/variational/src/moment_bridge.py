"""Exact combination of detector incidence, the Q upper bound and the repair polynomial."""
from fractions import Fraction as F
from pathlib import Path
import json
C=Path(__file__).resolve().parents[1]/'certificates'
def compute():
    # The two-graph penalty already suffices, without the optional variational refinement.
    upper=F(json.loads((C.parents[1]/'certificates/bounds.json').read_text())['penalties']['pair']['density_upper'])
    vals=json.loads((C/'imbalance.json').read_text());out=[]
    for row,m in zip(vals['cases'],[F(1,80),F(9,4000),F(17,2500),F(1,100)]):
        r=27*F(row['epsilon']);A=F(row['A']);B=F(row['B'])
        N=min(vals[k]['witness_count'] for k in ['missing','extra'])
        I=max(vals[k]['max_extensions_one_colour'] for k in ['missing','extra'])
        J=max(vals[k]['max_extensions_pair_colours'] for k in ['missing','extra'])
        c=720*F(N,27**4)*(1-r)**4-720*F(I,27**3)*(1+r)**3*m-720*F(J,27**2)*(1+r)**2*m/4
        assert c>0
        upper_error=upper/c
        gain=30*(min(map(F,row['gamma']))-(A*m+B*upper_error)/2)
        assert gain>0
        out.append({'max_part_deviation':row['epsilon'],'moment_ratio':str(m),'detector_slope':str(c),'unordered_error_upper':str(upper_error),'density_gain_per_error_lower':str(gain)})
    return out
if __name__=='__main__':print(json.dumps(compute(),indent=2))
