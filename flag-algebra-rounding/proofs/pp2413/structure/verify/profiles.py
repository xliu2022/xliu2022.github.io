"""One-dimensional sufficient conditions. All bounds are outward integers or rational."""
from fractions import Fraction as F
from pathlib import Path
import sys
if not __debug__:raise RuntimeError("no -O")
# x, r, u scaled by 10^4
N=10000
# Small t in [0,.02]. The cut separates a block of length M<=.083.
# units 10^-8 per squared length, use an extra factor 10000
a=10**25
for t in range(200):
    # .00462+.57t
    R=4620+57*t
    for u in range(830):
        low=100*((2490-(u+1)-(t+1))*R-(u+1)*(100*(830-u)//2+100*(t+1)))-2500*(t+1)**2
        a=min(a,low)
assert a>0
print('PASS small t; lower',a,'/ 10^12')
# Large h in [.102,.251]. Use scale 10^8 for r
b=10**30
for w in range(1020,2510):
    R=max(462000+5700*(w-830),42500000*N//(2*N-4*w)-26100000)
    for u in range(w+1):
        d=2490-u-1
        z=max(0,u-830)
        low=d*(R if d>=0 else 25100000)-(u+1)*(w+1-u)*10000+462000*z+2850*z*z
        b=min(b,low)
assert b>0
print('PASS large h; lower',b,'/ 10^12')
# after the first horizontal run. h<=.169 and beta>=.249
assert F('.498')**2<F('.249') and F('.282')**2<F('.249')-F('.169')
assert F('1.7')*(F('.498')+F('.282'))**2>1
# profile parameter ranges via the supporting plane in the foundation
profile=Path(sys.argv[1]).read_text().split()
assert F('.20')-13*F('.105')/48>F('.17')
assert 4*F('1e-50')/3<F('.085')*F('1e-23')**2
assert F('1e-23')<F('1e-10')**2
for v,l,h in zip(profile,['.29690','.03225','.000363','.0000011'],['.29691','.03226','.000364','.0000012']):
    assert F(l)+F('1e-10')<F(v)<F(h)-F('1e-10')
assert F('.082')<(F('.29690')+F('.03225'))/4<(F('.29691')+F('.03226'))/4<F('.083')
assert F('.0048')<(F('.03225')+F('.000363'))/(4*(2-F('.29690')-F('.03225')))
assert (F('.03226')+F('.000364'))/(4*(2-F('.29691')-F('.03226')))<F('.0049')
assert 2*F('.18')**2<F('.065')
assert (F('.000364')+F('.0000012'))/(4*F('.935'))<F('.0001')
assert F('.0049')/F('.935')<F('.0054')
assert F('.0048')>F('.00462')+F('.57')*F('.0001')
assert F('1.7')>F('.60')*(2-4*F('.082'))**2
assert F('.425')/(2-4*F('.0831'))<F('.261')
assert F('.25')-F('.083')-F('.0001')>max(F('.164'),F('.00462')+F('.57')*F('.169'))
# h_{i+1} / h_i^{3/2} >= sqrt(8 gamma (a_{i+1} - h_i/15))/a_{i+1}
assert 4*8*F('.1047')/48*(1-F('.52')/15)/2>F('.18')**2
assert F('.18')**2*F('.935')**3>4*F('.0056')
for h in map(F,['.01','.169']):assert F('.60')*(h-F('.0056'))>F('1.7')*h*h
print('PASS adjacent run ratios, marginal profile test on the optimal paths')
