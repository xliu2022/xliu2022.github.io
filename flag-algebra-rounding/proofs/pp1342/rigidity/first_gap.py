"""Check the clean first-layer contradiction again using rational scalars.
Variables are t, d, b.  Bound both alternatives after clearing denominators.
"""
from fractions import Fraction as Q
from collections import Counter

def check(box):
    (t,T),(d,D),(b,B)=box
    l=max(Q('.270'),t-D); L=min(Q('.335'),T-d)
    if l>L or b>D-l+Q('.003'):return 0
    h=min(Q('.200')-b,D-l+Q('.003')-b)
    # x*(y-x/2) decreases with x and increases with y for x>y.
    W=D*(l-D/2);V=d*(L-d/2)
    F=V-b*(l-b/2)+Q('.00003462')+B*h/10
    if F<0:return 1
    if Q('.030')*F<Q('.448')*max(0,d-2*B)**2*max(0,l-2*B):return 2
    if 12*F>=Q('.112'):return None
    # If j < 1/12, then j*V >= b*(W-upper_cost).
    # Use l+h <= min(l+.2-b, d+.003-b).
    cost=B*min(L+Q('.2')-b,D+Q('.003')-b)/2+B*(L-b/2)**2/(4*(d-L/2+b))
    if V*F<Q('.112')*b*(W-cost):return 3

def verify():
    assert Q('.270')-Q('.205')/6-Q('.335')**2/(4*(Q('.395')-Q('.335')/2))>Q('.112')
    assert (Q(1,6)-Q('.8')*Q('.205'))/24>Q('.00003462')
    assert Q('.395')-Q('.205')>Q('.2')-Q(1,12)
    assert Q('.198837')/2-Q('.070')<Q('.030')
    q=[[(Q('.714'),Q('.742')),(Q('.395'),Q('.469')),(Q(1,12),Q('.2'))]]
    count=Counter()
    while q:
        box=q.pop()
        reason=check(box)
        if reason is not None:
            count[reason]+=1
            continue
        j=max(range(3),key=lambda i:(box[i][1]-box[i][0])*(2 if i==1 else 1))
        l,h=box[j]; m=(l+2*h)/3
        assert h-l>Q('1e-12')
        for x in [(l,m),(m,h)]:q.append(box[:j]+[x]+box[j+1:])
    print('PASS independent Z empty, leaves',sorted(count.items()),'nodes',2*sum(count.values())-1)
if __name__=='__main__':verify()
