"""Integer interval tests on the two real roots. Plain Python."""
import json
from math import gcd
from pathlib import Path

here = Path(__file__).resolve().parent/'results'
coordinates = json.loads((here/'coordinates.json').read_text())
poly = json.loads((here/'p1342.json').read_text())
xd = 10**coordinates['digits']
x0 = int(coordinates['x_floor'])
p85 = '1988365970277297061214268754024345131206428229265820097762038203337256832766707099578'

def isolate(f,b,d):
    # Coefficients of d^n f((b+t)/d). A strict sign change with
    # the linear part dominating the higher derivatives gives uniqueness.
    n=len(f)-1
    assert n==144 and gcd(*f)==1
    a=[f[-1]]
    scale=1
    for c in f[-2::-1]:
        scale*=d
        a=[c*scale+b*a[0]]+[a[i-1]+b*a[i] for i in range(1,len(a))]+[a[-1]]
    assert a[0]*sum(a)<0
    assert abs(a[1])>sum(k*abs(v) for k,v in enumerate(a) if k>=2)

def at_x(poly):
    # x0/xd <= x <= (x0+1)/xd; arithmetic on the grid 1/xd.
    l=h=0
    for c in reversed(poly):
        l=xd*c+min(x0*l,(x0+1)*l)//xd
        h=xd*c-(-max(x0*h,(x0+1)*h)//xd)
    return l,h

def irreducible31():
    """Rabin test in F_31[t], with 144 = 2^4 * 3^2."""
    def trim(a):
        while a and a[-1]==0:
            a.pop()
        return a
    def rem(a,b):
        a=trim(a[:])
        inv=pow(b[-1],-1,31)
        while len(a)>=len(b):
            k=len(a)-len(b)
            mult=a[-1]*inv%31
            for i,x in enumerate(b):
                a[k+i]=(a[k+i]-x*mult)%31
            trim(a)
        return a
    f=[c%31 for c in poly]
    assert len(f)==145 and f[-1]
    # Pack coefficients into 18-bit digits. No carry in a product.
    assert (1<<18)>144*30**2
    def pack(a):
        return sum(x<<(18*i) for i,x in enumerate(a))
    def mul(a,b):
        u=pack(a)*pack(b)
        return rem([((u>>(i*18))%2**18)%31 for i in range(len(a)+len(b)-1)],f)
    x=[0,1]
    y=x
    for i in range(1,145):
        base=y
        for _ in range(4):
            y=mul(mul(y,y),base)
        if i in (48,72):
            a,b=f,y[:]+[0,0]
            b[1]=(b[1]-1)%31
            trim(b)
            while b:
                a,b=b,rem(a,b)
            assert len(a)==1
    assert y==x
    print('PASS irreducible modulo 31 by Rabin test')

def main():
    isolate(coordinates['g'],x0,xd)
    for k in (12,20,85):
        isolate(poly,int(p85[:k]),10**k)
    for title in ('y','z'):
        for f in coordinates[title]:
            l,h=at_x(f)
            assert l*h>0
    assert poly[-1]>0
    irreducible31()
    print('PASS isolated coordinate and value roots, degrees 144 and 144')
    print('0.'+p85+' < p < 0.'+str(int(p85)+1)+' (identity checked by algebra.py)')

if __name__=='__main__':
    main()
