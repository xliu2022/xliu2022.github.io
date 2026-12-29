"""The rational test point is close enough to the optimizer for the residual estimate."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent/'base'))
from exact import family,params,parts,Q,math
if not __debug__:raise RuntimeError('Run without -O')
w,p=params(True)
a,b,c,d,e=w;X=[a,(c+d)/(1-a),b/(b+e),p]
assert [int(k*256) for k in X]==[62,127,206,140]
grad=[0]*4
for (t,i,j),r in family(True).items():
 v=360*math.prod(w[parts.index(q)]for q in t)*p**i*(1-p)**j*r
 A,B,C,D,E=map(t.count,parts)
 for k,(m,n) in enumerate([(A,6-A),(C+D,B+E),(B,E),(i,j)]):
  grad[k]+=v*(m/X[k]-n/(1-X[k]))
print('rational gradient upper',float(max(map(abs,grad))))
assert 600*max(map(abs,grad))<Q(1,10**23)
print('PASS outer masses and p within 10^-23 via I/100 curvature and change of coordinates')
