"""Bounds for the HM defect with the M-part bipartite."""
from joint import P,S,F,bern,check
import numpy as np
import aux
if not __debug__: raise RuntimeError("Please run with assertions enabled")
def middle():
 x,y,z=[aux.P({(j,):F(1)})for j in range(3)]
 a=F('.228')+F('.036')*x;t=F('.356')+F('.038')*y;Y=F('.23')*z
 X=1-a-t-Y
 H=120*a*t*X*Y; A=90*a*a*Y*Y; D=30*a*t*t*Y
 V=F('.0999')*(X-F('.16815824'))**2
 assert 3-3*F('.009')/F('.356')>F('2.924')
 assert 3+3*F('.00172')/F('.356')**2+6*F('.009')/F('.356')<F('3.2')
 print('PASS M',aux.bound(V+F('.00172')*(F('.75')*H-A/2-F('.13')),3),aux.bound(V+F('.00086')*(F('2.924')*H-A-F('3.2')*D-F('.04')),3))
def block(on,H,J,ex,ey,cc,tt):
 A,T,B,Z,V,x,y,c=[P({(j,):F(1)})for j in range(8)]
 a=F('.228')+F('.036')*A;t=F('.356')+F('.038')*T
 m=1-a-t;b=F('.042')*(2*B-1);w=F('.009')*Z
 i=(t+b)/2;d=(t-b)/2-w;n=t-d
 q=F('.16815824')+x;X=F('.16815824')+y;g=F('.09261191')+F('.55')*(x+y)+c
 r=m-q;s=X-g
 B0=r*q*(d*d+2*d*i)-r*d*i*i+(r-q)*i*w*n+r*d*d*w
 B1=(r-s)*(2*(n+g)*(q-g+s)-i*i-w*w-2*n*g-g*g-2*d*s-a*(r-s)/2)
 main=12*(B0+on*a*B1)
 R=F('.0028')
 AA=6*R*(F('.264')+R)*r**2+12*(R**3*r+R**2*(F('.264')+d)*r+R**4)
 cubic=on*a*((F('2.2275')*(x+y)+F('13.95')*c)*(x+y)**2-(15*(x+y)+60*c)*c*c)
 slack=main-AA-cubic-on*(F('.62')*(x+y)**2+F('2.95')*c*c)
 slack+=((ex-F('.001'))*x*x+(cc-F('.001'))*c*c)/(F('7.92')*H)
 slack+=((tt-F('.001'))*((a-F('.24575269'))**2+(t-F('.37530802'))**2)+(ey-F('.001'))*y*y+F('.13')*b*b)/(30*J)
 return slack
def main(h,g,tt,lo,target):
 H,G,J=F(h),F(g),F('.00043')
 th=F('.0028')/F('.228');mu=min(F('.009'),th)
 ex,ey,cc,tt=map(F,('.166','.075','.926',tt))
 assert F('.15')-F('4.65')*3*mu>tt
 assert 3*(F('.23')-F('5.06')*th-F('3.03')*mu)-F('.10')>ex+ey+F('.08')
 assert 3*(F('.55')-F('3.9')*th)>cc+F('.58')
 assert 3*F('.20')*(1-2*th)>F('.58')
 assert 30*J*6*F('.46')<F('.04')
 err=(ex**2*F('1e-16')+cc**2*F('9e-16'))/(F('.001')*F('7.92')*H)+(ey**2+2*tt**2)*F('1e-16')/(F('.001')*30*J)
 assert err<F('1e-8')
 for on in [1,0]:
  M=bern(block(on,H,J,ex,ey,cc,tt),5)
  M[...,0,0]-=int(S*F(lo))
  M-=np.eye(4,dtype=np.int64)*120000
  print('PASS scalar',h,g,lo,on,check(M),flush=True)
 rx,ry=F('.447'),F('.390')
 cost=2*rx*H+2*ry*G+6*F('.140')*J+(6*(H+G)**2+24*H*G+36*(H+G)*J+12*J**2)/3
 assert F(lo)-cost>F(target)
 print('PASS residual',F(lo)-cost,'>',target)
if __name__=='__main__':
 middle()
 main('.0014','.0033','.024','.0087','.0044')
 main('.0014','.0039','.024','.0087','.0039')
 main('.0014','.00640','.024','.0087','.0018')
