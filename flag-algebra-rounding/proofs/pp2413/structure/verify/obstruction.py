from fractions import Fraction as F
from itertools import combinations
if not __debug__: raise RuntimeError("Keep assertions")
def order(letters):
    def red(t):return ''.join(str(sorted(t).index(j)+1) for j in t)
    return red(['DAuBCv'.index(q) if q in 'DAuBCv' else -1 if q=='b' else 6 for q in letters])
h=F(1,16)
eps=F(1,10000)
w={k:h for k in 'ABCD'}
w.update(u=eps,v=4*h-eps,t=4*h,b=4*h)
def hit(s):
    a=F(1)
    for c in s:a*=w[c]
    return a
def copies(letters):
    return {''.join(sorted(t)):hit(t) for t in combinations(letters,4)if order(t)=='2413'}
before=copies('ACDBtbuv')
after=copies('ADCBtbuv')
gain=sum(after.values())-sum(before.values())
print('loss',sorted(before.keys()-after.keys()),'gain',sorted(after.keys()-before.keys()))
assert after.keys()-before.keys()=={'CDbu'} and 'ABCD'in before
assert gain<=h*h*eps/4-h**4
assert gain+2*(2*h)**4*F('.105')/24<0
print('PASS obstacle, stable sort change by density',24*gain,'with optimal L refilling upper',24*gain+2*(2*h)**4*F('.105'))
# The missing patterns are simple, hence their points must be in distinct cells.
B={'25314','41352','251364','314625','315264','351642','415263','416253','425163','463152','526413','531624','531642','536142'}
print('basis across cells:',[(t,order(t)) for k in (5,6)for t in combinations('ACDBtbuv',k)if order(t)in B])
assert order('CDBtu')=='41352'
def moved(t):
    return ''.join(str(sorted(t,key='bDABCuvt'.index).index(q)+1)for q in t)
lift=sum(hit(t)for t in combinations('ACDBtbuv',4)if moved(t)=='2413')
saved=24*(lift-sum(before.values())-h**4)+(4*h)**4*F('.104739955')
assert saved==F(14467,409600000)>0
print('PASS joint repair improvement exceeds',saved)
# 2*(sqrt(.18)-sqrt(.13))^2 < .0082
assert (F('.31')/2-F('.0082')/4)**2<F('.18')*F('.13')
