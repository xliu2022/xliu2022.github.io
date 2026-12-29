from fractions import Fraction as Q
from pathlib import Path
import sys
from anchor import stats
from anchor6 import six
from support import pullback
if not __debug__:raise RuntimeError('Assertions must be on')
dir=Path(sys.argv[1]); base=Path(__file__).resolve().parent
hosts=(base/'hosts.g6').read_text().split()
values=list(map(int,(dir/'check.out').read_text().splitlines()[:-3]))
audit=[list(map(int,r.split())) for r in (dir/'audit.out').read_text().splitlines()]
assert len({r[0] for r in audit})==len(audit)==len(values)==len(hosts)==12346
assert all(a>0 and 40320%a==0 for _,a,*_ in audit) and sum(40320//a for _,a,*_ in audit)==1<<28
assert [g+((360*h)<<200)for _,a,h,g in audit]==values
den=40320<<200
low=Q('.0655364332136159374956928123685')
upper=Q(max(values),den)
assert upper<low+Q(1,10**27)
good=[];other=[]
for h,v in zip(hosts,values):
    if pullback(h):
        good.append(v)
        _,_,z,e,tot=stats(h);f=six(h)
        assert z==e==tot==f[1]==f[2]==0
    else:other.append(v)
assert len(good)==257 and len(other)==12089
assert Q(max(other),den)<low-Q(5,10**6)
print('All labelled hosts covered. Two exact accumulators agree for',len(values),'isomorphism classes.')
print('maximum',upper,'excess over floor',float(upper-low),'outside slack',float(low-Q(max(other),den)))
print('All 257 compatible hosts pass both root tests.')
bad=Q(2,10**22)
assert (upper-low)/(upper-Q(max(other),den))<bad
a=Q(5,81)
t=Q(1,25);b=Q(1,20000)
assert low>a and low*(1-6*t)-a*(1-t)**6>15*b
p5=(low-2*bad/b)*t/5
assert p5>Q(1,2000)
eta=Q(8,10**19)
assert 2*bad/p5<eta
assert low-15*eta>Q('.065536433213615')
assert 10*15*eta/Q('.004')<(Q('2.35e-7')-eta)**2
print('p(C5) > 1/2000; ordered editing cost < 8e-19 before rebalancing, < 2.35e-7 after rebalancing.')
