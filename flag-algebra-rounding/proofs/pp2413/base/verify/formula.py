"""Direct count vs. the separated formula for unequal side lengths and paths."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
if not __debug__: raise RuntimeError('use Python without -O')
def test():
    rand=Random(2413)
    for repeat in range(75):
        p=[rand.randrange(2,6) for i in range(2)]
        letters='LR'*p[0]+'TB'*p[1]
        n=len(letters)
        w=[rand.randrange(1,200)for i in range(n)]
        if repeat%2: w[0]=400
        w=[F(v*4,sum(w))for v in w]
        def groups(L):return [i for i in range(n) if letters[i] in L]
        def num(L):return sum(w[i] for i in groups(L))
        X=groups('L')+groups('TB')+groups('R')
        Y=groups('B')[::-1]+groups('LR')+groups('T')[::-1]
        W=sum(w[i]*w[j]*w[k]*w[m] for i,j,k,m in combinations(X,4)
              if Y.index(k)<Y.index(i)<Y.index(m)<Y.index(j))
        l,t,r,b=map(num,'LTRB')
        def integr(first,second,u,v):
            x=y=A=B=F(0)
            for j in groups(first+second):
                if letters[j]==second:
                    y+=w[j]
                else:
                    h=w[j]
                    A+=y*h
                    B+=h*(u-x-h/2)*(v*y+y*y/2)
                    x+=h
            return A,B
        a,c=integr('L','R',t+l,b);d,e=integr('T','B',r+t,l)
        s=a+d
        W1=l*t*r*b-s*s/2+(b*(t+l)+t*r+s)*a+(l*(r+t)+r*b+s)*d-2*(c+e)
        assert W==W1
    print('PASS unequal path identity, 75 independent weighted counts')
def calc():
    u=F('0.104739955')
    assert F('0.000045586')/(5*u)<F('0.00008705')
    assert 1-210*F('.000130894')-42*F('.000064596')==F('.969799228')
    print('PASS rectangle and ten-point estimates')
test()
calc()
