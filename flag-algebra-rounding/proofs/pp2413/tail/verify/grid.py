"""Check an open sufficient neighborhood of the explicit candidate."""
from fractions import Fraction as R
if not __debug__:raise RuntimeError("assertions required")
p=R('.29690')
D=R('2')-R('.29691')
h=p+R('.03225')
hhi=R('.29691')+R('.03226')
assert R('.328')<h<hhi<R('.3297')
# Previous proof §22: first staircase's additional horizontals sum to < .0004,
# and H3 < .000366/1 leads to that bound. Use the strict bound for H3.
assert hhi+R('.000366')/(1-R('.065'))<R('.3297')
assert R(1)-hhi-R('.0004')>R('.670')
def G(x):return max(R('.016')+R('.55')*(x-R('.3297')), R('1.68')/(R('2.005')-x)-R('1.015'))
sl=[]
for i in range(135):
    x=R('.3297')+R('.005')*i
    hi=min(R('1.001'),x+R('.005'))
    lo=min(D/(2-x)-1,R('.670'))
    sl.append(lo-G(hi))
assert min(sl)>R('.00088')
print("candidate 135 lower tests, min slack >=",min(sl),float(min(sl)))
