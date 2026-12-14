"""Taylor coefficients of the Petersen six-point deficit on the tangent space."""
from fractions import Fraction as Q
from itertools import permutations,combinations
from math import factorial
from collections import Counter
from pathlib import Path
import numpy as np
from mass_bounds import sqrt_up
import argparse,json
HERE=Path(__file__).resolve().parent
def compute():
    L=Q(480,11111);blocks=[tuple(map(int,v.split())) for v in (HERE/'F26-sets.txt').read_text().splitlines()]
    incidence=Counter(p for b in blocks for p in combinations(b,2))
    assert len(blocks)==60 and len(incidence)==45 and set(incidence.values())=={20}
    main=Q(72,100)-15*L/10**4;norms=[]
    for j in range(3,7):
        T=np.zeros((10,)*j,dtype='int64')
        for b in blocks:
            for k in permutations(b,j):T[k]-=720*11111
        for i in range(10):T[(i,)*j]-=480*factorial(6)//factorial(6-j)
        raw={tuple(i):int(T[tuple(i)]) for i in np.argwhere(T!=0)}
        for axis in range(j):
            assert int(abs(T).max())*20<2**63
            T=10*T-T.sum(axis=axis,keepdims=True)
        sq=sum(a*int(T[key]) for key,a in raw.items())
        norms.append(Q(sq,11111**2*factorial(j)**2*10**(12-j)))
    out={}
    for ppm in (16,100,300,647,1000):
        s=Q(ppm,10**6);gain=main-sum(sqrt_up(n*s**(j-2)) for j,n in enumerate(norms,3));out[ppm]=str(Q(gain*10**8//1,10**8))
    return dict(pair_incidence=20,quadratic=str(main),squared_norms=list(map(str,norms)),lower_D_over_s=out)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args();v=compute();print(v,flush=True)
    if a.out:a.out.write_text(json.dumps(v,indent=2)+'\n')
