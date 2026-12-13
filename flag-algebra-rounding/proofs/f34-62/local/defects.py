"""Exhaust all first-layer colorings and check the initial single-defect obstruction."""
from model import *
result={}
for case in EDGES:
    data,zero,singles,mult,hist=catalog(case)
    assert sum(hist.values())==46656 and hist[0]==9 and hist[1]==(87 if case==34 else 45)
    L,G=margins(case,[Q(1,9)]*3+[Q(2,9)]*3,[Q(1,9)]*3+[Q(2,9)]*3)
    d=L[0,1]-G[0,1];assert (d<0)==(case==34)
    gap=min(sum(Q(2 if k>=3 else 1,9)-Q(7,2000) for k in range(6)
            if template(case,i,k)>=0 and template(case,j,k)>=0 and template(case,i,k)!=template(case,j,k))
            for i,j in combinations(range(6),2))
    assert gap>Q(1,5)
    result[case]=dict(assignments=6**6,histogram=dict(sorted(hist.items())),no_error_occupancies={''.join(map(str,n)):m for n,m in zero.items()},single_error_RR_coarse_margin=str(d),minimum_profile_separation=str(gap))
print(json.dumps(result,indent=2))
