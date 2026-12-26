"""Pass from the first flag certificate to the balanced-partition cost."""
from gate import Q,base,T,P,C
import multiprocessing,os
if not __debug__:raise RuntimeError('enable assertions')
cost=Q('.0588')
limit=Q('.124')
radius=Q('.55')
coeff=Q('.13363')
top=Q('8.064')
def symmetric(w,s):
 u=s*coeff
 return (w-u)**6*(8*w+48*u)
def preliminary():
 delta=Q('.0103125')
 assert (1-Q('.01'))**2/Q('.01')>cost/delta
 assert Q('4.5')**2*(1/Q('5.5')+1/Q('1.5'))>cost/delta
 assert Q(5,7)**7+21*Q(5,7)**6<8-7*cost/T-top*(Q('5.5')/8)**6 # 10.59 < 7/.24
 assert Q('10.59')<7/T
 assert coeff**2*56<1
 assert cost/T==Q('.245')
 w0=1-cost/T/8
 assert radius/w0<Q('.7') and T/w0<Q('.27') and w0>P*radius+Q('.01')
 # Test s=.55 for any admissible partition of cost <=.0588
 for i in range(2450):
  l=Q(i,10000);u=Q(i+1,10000)
  assert symmetric(1-l/8,radius)<8-7*u-Q('10.59')*(cost-T*l)-top*Q(3,8)**6
 r=[Q(1)]
 for k in range(1,6):r.append((C*r[-1]+sum(r[:-1]))/k)
 tail=sum((6-i)*r[i]*radius**(i-3)for i in range(3,6))
 assert tail<Q('5.6')
 print('PASS seed and dispersion, Newton tail',tail,float(tail))
def box(j):
 todo=[(Q(j,1000),Q(j+1,1000),Q(0),radius,0)]
 count=dep=0
 while todo:
  a,b,l,h,t=todo.pop()
  count+=1;dep=max(dep,t)
  e=cost-T*a
  d=max(0,limit-Q('.245')*b-b*b/8-Q('.6')*h*h)
  if d>e:continue
  w=1-a/8
  c,g,y,m,*_=base(a,b,h)
  # (5) sharpened Newton remainder, valid on the whole ball s<=.55
  moment=min(2*T,T+2*e/T)
  B=g+(8-Q('5.6'))*h**3-y*moment-(m+24*moment+4*e)*e/2
  if 8-7*b-symmetric(w,l)-top*((w+P*h)/8)**6+B*(e if B<0 else d)>0:continue
  assert t<36,(a,b,l,h)
  if 3*(b-a)>h-l:
   u=(a+b)/2
   todo.extend([(a,u,l,h,t+1),(u,b,l,h,t+1)])
  else:
   u=(l+h)/2
   todo.extend([(a,b,l,u,t+1),(a,b,u,h,t+1)])
 return count,dep
if __name__=='__main__':
 preliminary()
 with multiprocessing.get_context('fork').Pool(min(32,int(os.getenv('OMP_NUM_THREADS','24'))))as p:
  r=p.map(box,range(245),chunksize=1)
 print('PASS Phi <',limit,'boxes',sum(n for n,d in r),'max depth',max(d for n,d in r))

