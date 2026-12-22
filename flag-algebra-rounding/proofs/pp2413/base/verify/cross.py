"""Independent lower check. Integrate the actual path moments, not the dual loss."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product

def patterns():
    # Read opposite-side words independently, sorted by middle values or positions.
    got=[]
    for k in range(5):
        for b in product('LR',repeat=k):
            for a in product('TB',repeat=4-k):
                L=[j for j in range(k) if b[j]=='L']
                R=[j for j in range(k) if b[j]=='R']
                T=[j+k for j in range(4-k) if a[j]=='T']
                B=[j+k for j in range(4-k) if a[j]=='B']
                x=L+list(range(k,4))+R
                y=B[::-1]+list(range(k))+T[::-1]
                if [1+y.index(j) for j in x]==[2,4,1,3]:
                    got.append(''.join(b)+'/'+''.join(a))
    assert set(got)==set('/BTBT L/TBT R/BTB LR/TB LRL/B RLR/T RLRL/'.split())
    print('mixed words',got)

def test():
    c,*steps=map(F,(Path(__file__).resolve().parents[1]/'cert/profile.txt').read_text().splitlines())
    D=2-c
    u,v=F(2),F(1)
    flats=[]
    for j,d in enumerate(steps+[F(0)]):
        if j%2:
            new=(D+d)/u
            flats.append((2-new,2-v,u-1))
            v=new
        else:
            new=(D-d)/v
            flats.append((2-u,2-new,v-1))
            u=new
    assert u*v==D and v<u
    flats.sort()
    end=F(0)
    gaps=[]
    for l,r,y in flats:
        assert 0<=end<=l<r<=1 and 0<=y<=1
        if l>end:gaps.append((end,l))
        end=r
    if end<1:gaps.append((end,F(1)))
    assert gaps==[(2-u,2-v)]
    # log(u/v) from the series for -log(1-z), z=1-v/u.
    true_z=1-v/u
    z=F(true_z*10**85//1,10**85)
    LOG=sum(z**j/j for j in range(1,255))
    err=z**255/(255*(1-z))+(true_z-z)/(1-true_z)
    a=D*LOG-u+v+sum(y*(r-l) for l,r,y in flats)
    B=D**2*(1/v-1/u)-2*D*LOG+u-v
    b=B+sum(y*y*(r-l) for l,r,y in flats)
    t=2*B-D**2*LOG+2*D*(u-v)-(u*u-v*v)/2+sum(y*y*(r*r-l*l)/2 for l,r,y in flats)
    S=(1-a)**2+4*(a-b)+a*a-2*(b-t)
    bonus=sum((r-l)**4 for l,r,y in flats)
    assert 0<a<1 and 0<bonus<1
    # Absolute derivative of S in LOG is below 100 (0<=a<=1, D<=2).
    P=24*(S-100*err)/(256-4*bonus)
    assert P*10**50//1==10473995500820011791724159904931390910812221346661
    print('PASS direct integral with',len(flats),'flat intervals')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O')
    patterns()
    test()
