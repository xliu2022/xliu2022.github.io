"""Auxiliary scalar bounds. Exact Bernstein subdivision."""
from scalar import *
from near import grouped
from math import prod
def bound(P0,n,k=0):
 count=0
 assert all(all(j<n for j in key)for key in P0)
 if not any(P0.values()):return 0
 A=bern(P0,n)[...,0,0]
 def test(A,dep=0):
  nonlocal count
  count+=1
  if np.min(A)>10000:return
  assert dep<70,(k,np.min(A)/S)
  j=max(range(n),key=lambda i:np.max(abs(np.diff(A,axis=i,n=2)))if A.shape[i]>=3 else 0)
  for child in children(A,j):test(child,dep+1)
 test(A)
 return count
def middle():
 x,y,z=[P({(j,):F(1)})for j in range(3)]
 a=F('.228')+F('.036')*x;t=F('.356')+F('.038')*y;Y=F('.23')*z
 m=1-a-t;X=m-Y
 h=120*a*t*X*Y;U=(X-F('.16815824'))**2
 w=[F('.00206'),F('.006402'),F('.005335'),F('.005335')]
 c=[90*a*a*Y*Y-F('.8')*h,30*a*t*t*Y-F('.665')*h,6*m*t**3-F('.46')*h,t**4-F('.085')*h]
 cnt=bound(h+20*U-F('.30001'),3)
 for i in range(1,16):
  f=sum(w[j]*c[j]for j in range(4)if i>>j&1)
  cnt+=bound(F('.2199')*U-f-F('.00000001'),3,i)
 print('PASS middle',cnt)
def effects():
 x,y=[P({(j,):F(1)})for j in range(2)]
 r=F('.23')*x;d=F('.151')+F('.080')*y
 G=grouped()
 for tag,gr in G.items():
  for name,Z in gr.items():
   v=dict(A=F('.264'),Z=F('.0053'),N=F('.394')-d,Q=F('.416')-r,R=r,D=d)
   pol=sum(a*prod(v[t]for t in s)for s,a in Z.items())
   maxb=-bern(-pol,2)[...,0,0].min()/S
   cap={'x':F('.447'),'y':F('.390'),'AM':F('.140'),'MM':F('.46')}[tag]
   assert -bern(-pol,2)[...,0,0].min()+10000<cap*S
   print(tag,name,maxb)
 assert set(G['MM'])=={'DD','DN','ND','NN'}
 from collections import Counter
 assert G['MM']['DD']==Counter({'NR':2,'QR':2})
 assert G['MM']['DN']==G['MM']['ND']==Counter({'NR':4,'DR':2,'QR':2})
 assert G['MM']['NN']==Counter({'AR':2,'DR':2,'NQ':2,'NR':2,'NN':1})
 n=F('.125')+F('.118')*y
 print('MM comparison',bound(n*n+2*(F('.228')-n)*r+2*(n-r)*(F('.416')-r),2))
 assert 2*F('.447')+(6*F('.01375')+12*F('.00845')+24*F('.000679'))/3+F('1.2')<F('2.17')
 assert 2*F('.390')+(6*F('.01375')+12*F('.0053')+24*F('.000679'))/3<F('.84')
 assert 6*F('.14')+(12*F('.01375')+12*F('.000679'))/3<F('.90')
if __name__=='__main__':middle();effects()
def constants():
 hi=F('.264');U=F('.000679');th=F('.024')
 assert F('.00530')/F('.228')<th
 assert F('.415')-hi>=F('.151') and F('.45')-F('.228')+F('.00845')<F('.231')
 assert F('.151')/F('.394')>F('.38') and F('.231')/F('.356')<F('.65')
 assert F('.001067')/F('.356')<F('.003')
 assert 3*(F('.23')-F('1.04')*th-F('1.03')*F('.009'))-F('.22')-18*F('.04421')**2/4>F('.358')
 assert F('.15')-F('3.65')*F('.027')>F('.051')
 assert F('1.65')*(1-2*th)>F('1.57')
 assert 30*(hi*F('.0297')+U*F('5.61'))<F('.358')
 assert 30*hi*F('.196')<F('1.57') and 30*U*F('2.41')<F('.051') and 30*U*13<F('.27')
 a0,b0,t0,p0=[F(k,10**30)for k in (245752693193964558698730951179,305329998821230738239468275932,375308015141562171840906439710,550742619792644655308429171315)]
 qstar=F('.16815824');gstar=F('.09261191')
 for z in [b0*p0-qstar,b0*p0*p0-gstar,a0-F('.24575269'),t0-F('.37530802')]:
  assert abs(z)<F('0.000000009')
 D=F('.112')*2-2*qstar
 clow=-gstar-F('.55')*(F('.416')-2*qstar)
 assert hi*(F('2.2275')*D+F('13.95')*clow)>-F('.62')
 assert hi*(24*F('.416')+36*qstar-60*gstar)<F('2.95')
 err=0
 for old,new,eps,scale in [('.0296','.0297','1e-8',4000),('.195','.196','3e-8',4000),('5.6','5.61','1e-8',1),('2.4','2.41','1e-8',2)]:
  err+=F(new)*F(old)*F(eps)**2*scale/(F(new)-F(old))
 assert err<F('1e-8')
 print('PASS budgets and rounding',float(err))
if __name__=='__main__':constants()
