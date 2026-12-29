"""Degree intervals in F63 maximizers. All proof data are integer factors."""
from pathlib import Path
from fractions import Fraction as Q
from rootLP import compute
from products import compute_map
from plus import extras
import exact,exactplus
if not __debug__:raise RuntimeError('assertions required')
# A slightly weaker upper bound than the round 12 bound.
MIN=Q('.08991073600177')
MAX=Q('.090513')
TAGS='a00-15 a15-20 a20-25 b25-28 b28-29 m290-295 m699-700 m700-710 c71-72 b72-75 b75-80 a80-90 a90-100'.split()
def audit():
    c=compute()
    M=compute_map(c)
    c.update(extras(c))
    intervals=[]
    for tag in TAGS:
        lo,hi=[Q(int(x),1000 if tag[0] in 'jkm' else 100) for x in tag[1:].split('-')]
        assert lo<hi
        fn=exact if tag[0] in 'abm' else exactplus
        fn.check(c,M,Path(__file__).resolve().parent/'certs'/('cert-'+tag+'.npz'),lo,hi,MIN,MAX)
        intervals.append((lo,hi))
    for a,b in [(Q(0),Q('.295')),(Q('.699'),Q(1))]:
        x=a
        for lo,hi in sorted(intervals):
            if lo<=x:x=max(x,hi)
        assert x>=b
    print('F63 degree exclusions PASS')
if __name__=='__main__':audit()
