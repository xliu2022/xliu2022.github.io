"""Exact scalar part of the seven-cycle theorem. Standard library only."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict
import sys
if not __debug__:raise ValueError('enable assertions')
L=F(120,2801);U=F('.044');d=F('.00104');c=F('.04');b0=F('.013')
v=F('.926')
def start():
    K=2**46
    A,H,C,T=[F(u,K)for u in (17684962451404,18392360949,413579334314,-24282575707)]
    assert C>F('.023')*A and d*A>H and A>0 and -1<T<0
    assert 1+2*T/3>0 and L+H/(1+2*T/3)<U
    y=F('.095')
    assert F(15,32)*y*(1-y)**4+F(15,8)*y*y*(1-y)**3<L
    assert 5*y**4<L
    assert d/F('.004')==F('.26')
    for lo,hi in [(F('.014'),F('.1')),(F('.1'),F('.26'))]:
       assert 1-(1-lo)**6-hi**6-6*hi**5/L>d*75
    assert F('.004')+F('1.02')*(y-F('.014'))>2*c
    assert d/(2*c)==b0
    assert 7*F('.081')**2>d/F('.023')
    assert 2*(1-b0)/7-F('1.2')*F('.081')>F('.18')
    assert F('1.2')**2>F(10,7)
    assert F('.009')*(F('.18')-F('.04')-b0)>d
    assert F('1.415')**2>2 and 7*(F('.081')+F('1.415')*F('.009')+2*b0)/(1-b0)<F('.95')
    assert c/(1-b0)<F('.04053') and 1/(1-b0)**2<F('1.027')
    assert v*v>F(6,7) and 9*F('.437')**2>F(12,7)
    assert F(6,7)*(F(1,8)+F(1,18))-F(1,48)<F('.14')
    assert F(1,256)*F(1,5)*F(4,5)**4+F(1,64)*F(2,5)**2*F(3,5)**3<F('.00145')
    assert F(150,7)*F('.15')**2<F('.7')**2
    assert F(2,5)+F(2,25)*F('.7')+F(1,125)*F('.7')**2+F(1,3125)*F('.7')**3<F('.47')
    assert F('.47')*12==F('5.64')
    print('PASS exact preliminary constants',flush=True)
class P:
    def __init__(self,a):
        self.s=a.s if isinstance(a,P)else a if type(a)==dict else {(0,0):F(a)}
    def __add__(self,b):
        h=defaultdict(F,self.s)
        for i,j in P(b).s.items():h[i]+=j
        return P(dict(h))
    __radd__=__add__
    def __neg__(self):return -1*self
    def __sub__(self,b):return self+(-P(b))
    def __rsub__(self,b):return P(b)+(-self)
    def __mul__(self,b):
        h=defaultdict(F)
        for (x,y),a in self.s.items():
            for (u,t),k in P(b).s.items():h[x+u,y+t]+=a*k
        return P(dict(h))
    __rmul__=__mul__
    def __pow__(self,n):
        h=P(1)
        for i in range(n):h=h*self
        return h
    def __truediv__(self,b):return self*(1/F(b))
    def bern(self,left,right,width):
        n=max(i for i,j in self.s)
        m=max(j for i,j in self.s)
        def maprow(i,l,a):
            return sum(F(comb(i,r)*comb(l,r),comb(n,r))*(right-left)**r*left**(i-r) for r in range(i+1))
        B=[[maprow(i,l,n) for i in range(n+1)] for l in range(n+1)]
        Y=[[F(comb(k,j),comb(m,j))*width**j for j in range(m+1)]for k in range(m+1)]
        return [[sum(a*row[i]*col[j] for (i,j),a in self.s.items())for col in Y]for row in B]
def bisect(u):
    l=[];r=[]
    while u:
       l.append(u[0]);r.append(u[-1])
       u=[(a+b)/2 for a,b in zip(u,u[1:])]
    return l,r[::-1]
def halves(block):
    v=[bisect(row)for row in block]
    for t in [0,1]:yield list(zip(*(p[t]for p in v)))
def test(block,l=0):
    if min(map(min,block))>=0:return (1,l)
    assert l<20,(l,min(map(min,block)))
    a,b=[test(x,l+1)for x in halves(block)]
    return (a[0]+b[0],max(a[1],b[1]))
def run():
    r=P({(1,0):F(1)});b=P({(0,1):F(1)});t=1-b
    D=F('.04053')
    gap=F(720,7**6)*(F('2.5')-(F(4,3)-r*r/3)*v*r-F(15,56)*r*r-F(2,5)*v**3*r**3-F('.14')*r**4)-U/7**6*(15+20*v*r+15*r*r+6*r**3+r**4)
    B=F('.02949')-F('.0593')*r-F('.0355')*r*r-F('.016')*r**3-F('.00376')*r**4
    J=F('.1008')+F('.09885')*r+F('.0714')*r*r+F('.0157')*r**3
    H=6*((1+F('.437')*r)/7)**2
    z=7*c*(1-v*r)
    prob=z-z*z/2
    lin=6*((1+v*r/6)**5-1)+F('.00145')*(1+v*r)**5
    a=F('2.2')-F('2.81')*r-F('5.64')*r*r
    assert min(map(min,a.bern(0,F('.15'),b0)))>0
    for k in [0,1]:
        E=k*F('1.027')*(d-2*c*b)
        G=B-4*D*J-F(8,3)*D*D-3*E*(F(2,3)+H)
        core=t**6*(gap*r*r+15*E*G)
        root=6*b*t**5*(F(120,16807)*(a*prob-(1-prob)*lin+F(6,16806))-F(15,4)*E)
        pre=core-U*b*b*(15-20*b+15*b*b-6*b**3+b**4)
        both=core+root-U*b*b*(15+40*b-45*b*b+24*b**3-5*b**4)
        for stage,z,l,h in [('pre',pre,F('.15'),F('.95')),('main',both,F(0),F('.15'))]:
           out=(z-F('.0005')*(r*r+E+b)).bern(l,h,b0)
           print('PASS',stage,k,'degree',len(out)-1,len(out[0])-1,'rectangles/depth',test(out))
if __name__=='__main__':
    start();run()
