"""Check the weighted paw inequality against freshly regenerated exact slack numerators."""
from pathlib import Path
import sys,itertools,subprocess,tempfile
from fractions import Fraction as F
import gzip
if not __debug__:raise RuntimeError("Use Python without -O")
folder=Path(__file__).resolve().parent if len(sys.argv)==1 else Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix='verify-paw-') as p:
 dst=Path(p)/'slacks'
 result=subprocess.check_output([sys.executable,'-B',str(folder/'verify.py'),'--slacks',str(dst),'--workers','12'],text=True)
 print(result,end='')
 den=int(result.split('slack_denominator ')[1].split()[0])
 assert den>0 and 'upper 5/32' in result
 lines=dst.read_text().splitlines()
 if (folder/'slacks.gz').exists():assert dst.read_bytes()==gzip.open(folder/'slacks.gz','rb').read()
assert len(lines)==12346
# On 6 vertices F33 has an isolated point and a universal point among the other five.
# After removal of these two, the remaining degrees are 2,1,1,0.
def is_target(nbr):
 if sorted(nbr.values())!=[0,1,2,2,3,4]:return False
 return True
# This degree sequence alone specifies F33. Also check this independently below.
target={frozenset(tuple(sorted([p[i],p[j]])) for i,j in [(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)])
 for p in itertools.permutations(range(6))}
assert len(target)==360
best=1; used=0
for line in lines:
 name,num=line.split();sl=F(int(num),den)
 v=''.join(f'{ord(x)-63:06b}' for x in name[1:]);g={(i,j)for j in range(8)for i in range(j)if v[j*(j-1)//2+i]=='0'}
 count=0
 for subset in itertools.combinations(range(8),6):
  sub=frozenset((i,j)for i,j in itertools.combinations(range(6),2) if (subset[i],subset[j])in g)
  assert (sub in target)==is_target({i:sum(i in s for s in sub)for i in range(6)})
  count+=sub in target
 if count:
  used+=1
  if sl*28/count<best:best=sl*28/count;worst=name
assert used==2014
print('maximal directly readable coefficient',best,'approx',float(best),'on',worst)
assert best>F(27,125)
print('PASS p(H)+27 p(F33)/125 <= 5/32, strict when p(F33)>0')
