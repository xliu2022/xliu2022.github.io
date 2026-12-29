"""Rational arithmetic for the pentagon criterion for a true F44 maximizer."""
from pair_cert import C,I
from pathlib import Path
from fractions import Fraction as Q
from math import comb
if not __debug__:raise RuntimeError('enable assertions')
table={}
for line in Path(__file__).with_name('values.projected').read_text().splitlines():
    k,r,u,b,v,g,w,j=map(int,line.split())
    table[k,r]=tuple(Q(x,100)for x in [u,v,w])
u=Q(24,20**4)
a,b=Q('.27'),Q('.28')
K=Q('.000180');P=Q('1.08');q=Q('.28')
def recover(t):
    assert 0<t<1
    def d(z):return 1-1/(1+z+z*z/2+z**3/6)
    lo=0;hi=300000
    while lo+1<hi:
        mid=(lo+hi)//2
        if d(Q(mid,10**5))>t:hi=mid
        else:lo=mid
    z=Q(hi,10**5)
    assert d(z)>t
    return z

def step(i):
    # Upper endpoint R and enlarged upper endpoint R' for the rows.
    R=Q(i,1000);r0=R-Q('.001')
    E=K-P*(r0/20)**2
    assert E>=0
    gamma=q-P*r0/10
    e=E/gamma
    w=(1+R)/20;z=(1-R)/20
    mass=Q('2.34')+Q('1.89')*(10*R+5*R**2+R**3)
    H=Q('.0945')-mass*(R/20)**2-10*6*216*w**3*e
    assert H>Q('.093')
    T=((i+9)//10)*10
    delta,v1,v2=[min(table[j,T][k]for j in [135,140]) for k in range(3)]
    assert 0<delta<min(v1,v2)
    alpha=630-2304*b-(630*((1+R)**4-1-4*R)+216*b*((1+R)**5-1-5*R))/20
    m=2/(1+R)
    surplus=alpha-delta+(v1-delta)*m+(v2-delta)*m*m/2
    assert m>1 and surplus>0
    def bound(e):
        loss=(Q('5.44')+432*w*w+5760*b*w**3)*e/u+(1+R)**4*(1+9*b*(1+R))/24+20*b*(1+R)**5/120
        return recover(loss/delta)
    r=bound(e)
    assert (1+R)*r/10+K/q<gamma
    t=bound(E)
    D=w*t;mu=E/(8*z-D)
    assert 0<8*z-D and 2*(D+mu)<8*z-D
    R1=R+29*mu;Z=2*(D+mu)
    assert R1<Q('.3')
    def poly(vec):return sum(x*R1**d for d,x in enumerate(vec))
    result=[]
    for j in [1,4,9]:
        terms=[]
        for k in [5,6]:
            p=k-2
            base=min(2*v[0]-poly(v)for v in I[j,k])/20**p
            f,s=C[j,k]
            one=Z*poly(f[0])/20**(p-1)/2
            two=Z**2*poly(s)/20**(p-2)/3
            high=sum(comb(p,l)*(2*Z)**l/(l+1) for l in range(3,p+1))
            terms.append(base-p*one-comb(p,2)*(two+E)-high)
        result.append(min(terms[0]+5*x*terms[1] for x in [a,b]))
    assert min(result)>Q('.0046')
    return H,r,t,min(result),R
if __name__=='__main__':
    assert P*(Q('.259')/20)**2>K and P*(Q('.258')/20)**2<K
    assert q>P*Q('.259')/10 and q>2*P*Q('.259')/20 and K/q<Q('.259')/20
    x=Q(28,33);y=1-x;h=Q(720,7619)
    assert x/(20*y)==b and Q('.84462')/(20*Q('.15538'))>a
    assert h-Q('.000000377')>Q('.0944')
    assert x**5*Q('.093')+5*x*y**4*Q('.0944')>Q('.040858428')
    assert x**4*Q('.093')>4*y**3*Q('.0944')
    for m,t in [(4+80*b,80*b),(80*b,80*b-40*b*Q(32,81))]:
        assert 4*m**3/(27*t**2)<Q('5.44')
    assert 40*b*Q(3,8)<Q('5.44')
    rows=[step(i)for i in range(1,260)]
    for i,op in enumerate([min,max,max,min]):
        row=op(rows,key=lambda v:v[i])
        print(['H','first distance','second distance','pair gain'][i],float(row[i]),'at',float(row[-1]))
    print('PENTAGON PASS',K,P,q)
