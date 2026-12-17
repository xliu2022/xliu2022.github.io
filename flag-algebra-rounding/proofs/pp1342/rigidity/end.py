"""Bound the right mass following a point at the lower edge of R."""
from fractions import Fraction as Q
from collections import Counter
K=Q(19883,600000)
d=Q(307,1000)
B=Q(7,100)
sixth=Q(1,6)
def terminal(bounds):
    (s,S),(a,A),(e,E)=bounds
    E=min(E,S)
    if a>min(E,1-s-d) or e>S:return 0
    l=1-s-d
    v=min(sixth*E**3, Q(9,8)*E*(E-a)**2)
    T=(1-e-a)**2/2-d*max(0,s-E)
    if A*T+v<K:return 1
    H=B-l*(S-e)-A*E
    if H>0 and A*T+v-d/E*(a*H-v)<K:return 2
def verify():
    count=Counter()
    stack=[(((Q('.215'),Q('.34')),(Q(0),Q('.34')),(Q(0),Q('.34'))),0)]
    md=0
    while stack:
        box,depth=stack.pop()
        md=max(md,depth)
        assert depth<70,(box,depth)
        k=terminal(box)
        if k is not None:count[k]+=1;continue
        j=max(range(3),key=lambda i:box[i][1]-box[i][0])
        x,y=box[j];m=(x+y)/2
        for t in [(x,m),(m,y)]:stack.append((box[:j]+(t,)+box[j+1:],depth+1))
    print('PASS minimal height, cases',sorted(count.items()),'depth',md)
if __name__=='__main__':verify()
