"""Construct the exact linear score for a branch certificate."""
from fractions import Fraction as R
from pathlib import Path
from math import lcm
import sys,json
def score(label):
 d=json.loads((Path('certs')/(label+'.json')).read_text())
 a,b,v,c=[R(d[k]) for k in ['a','b','v','c']]
 x,y,z,*extra=[R(m,10**11)for m in d['multipliers']]
 assert 0<=a<=b<=1 and min(x,y,z)>=0 and c>0
 # Constant and 25 graph features. E[feature 1] = 420 q and E[feature 2] = 2520 q^2.
 f=[R(0)]*41
 k=-a*x+b*y-a*b*z
 f[1]=(x-y+(a+b)*z)/420
 f[2]=-z/2520
 name=d['mode']
 if name=='joint':
    # For each edge anchor there are five further positions.
    # The two auxiliary positions give the factor (I-t)(I'-t).
    t=R(d.get('center','0'));assert 0<=t<1
    k3=c/(1-t)**2
    f[30]+=k3*v/1120;f[36]-=2*t*k3*v/280;f[0]+=t*t*k3*v/56
    # Each anchor has ten choices of test triple. Its weight is
    # nine times the probability of three distinct colours.
    f[35]-=k3/5040;f[37]+=t*k3/5040;f[34]-=t*t*k3/5040
    w,=extra;assert w>0 and R(d['alpha'])==0
    target7=R(d['v7'])
 elif name=='r7':
    w,target7=c,v
    assert not extra
 else:raise ValueError(name)
 # There are 56 five-position anchors. Their test weights have denominator 49.
 f[4]+=w*target7/56;f[29]-=w/(56*49)
 h=[k]+f
 d0=4*10**22
 mult=lcm(d0,*(j.denominator for j in h))
 return ['certs/'+label+'.cert',mult//d0]+[j.numerator*(mult//j.denominator)for j in h]
if __name__=='__main__':
 for label in sys.argv[1:]:print(*score(label))
