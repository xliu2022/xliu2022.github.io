from hm7 import *
def extra(h,g,tt,lo,target):
 H,G,J=F(h),F(g),F('.00043')
 th=F('.0028')/F('.228')
 ex,ey,cc,tt=map(F,('.166','.075','.326',tt))
 assert 3*(F('.55')-F('3.9')*th)>cc+F('.58')+F('.60')
 for on in [1,0]:
  M=bern(block(on,H,J,ex,ey,cc,tt),5)
  M[...,0,0]-=int(S*F(lo))
  M-=np.eye(4,dtype=np.int64)*120000
  print('PASS extra scalar',h,g,lo,on,check(M),flush=True)
 rx,ry=F('.447'),F('.390')
 cost=2*rx*H+2*ry*G+6*F('.140')*J+(6*(H+G)**2+24*H*G+36*(H+G)*J+12*J**2)/3
 assert F(lo)-cost>F(target)
 print('PASS residual',F(lo)-cost,'>',target)
if __name__=='__main__':
 extra('.0014','.0033','.024','.0048','.0005')
def column():
 # Original 30-place trial parameters, each true parameter within 1e-21.
 v=[F(k,10**30)for k in (245752693193964558698730951179,305329998821230738239468275932,187654007570781085920453219855,550742619792644655308429171315)]
 eps=F('1e-21')
 a,b,c,p=[x-eps for x in v]
 A,B,C,P=[x+eps for x in v]
 e=1-A-B-2*C;E=1-a-b-2*c
 u=e+b*(1-P)**3;U=E+B*(1-p)**3
 l=b*p*p*(1-P);L=B*P*P*(1-p);d=b*p*(1-P)**2
 assert 720*a**3*(d*l+u*d-U*L)>F('.00679119')
 v=F('.000020')
 G=F(15,16)*e**5*(1-E)
 D=F(15,16)*e**4*(5-6*E);D1=F(15,16)*E**4*(5-6*e)
 r=F('.01')-F('.023')*P**4
 assert e>0 and E<F('.14') and D>v and r>0
 assert 4*r*(G-v*E)>(D1-v)**2
 print('PASS weighted column estimate')
if __name__=='__main__':column()
