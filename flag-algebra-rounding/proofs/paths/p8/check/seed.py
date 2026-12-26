"""Transfer the quantitative result to the original two ratios."""
from fractions import Fraction as Q
import sys
if not __debug__:raise RuntimeError('enable assertions')
def verify(x,b,T,goal,lam):
 assert 2*x>b
 # r,y are the positive parts of the largest two deviations from 1.
 # At y=0 omit its contribution to H and use eight other groups.
 n=0
 def rec(l,h,a,c,u,v,i,kind):
  nonlocal n
  n+=1
  if u>h:return
  loss=l*l/(1+l)+u*u/(1+u)
  if kind==2:loss+=(l+u+a)**2/(7-l-u)
  if kind==1:loss+=(l+a)**2/(8-l)
  if kind==0:loss+=a*a/9
  V=b-x*loss-T*a
  if V<0:return
  off=max(v,(h+v-Q('.1'))/Q('2.1'))
  # s^2 = sum(a_i-1)^2-z^2/9 <= (1+h)H - z^2/9.
  # The coefficient of H after adding the correction for D is nonpositive.
  k=(h+off)/2+c
  slope=x*(1+k)-lam*(1+h)
  if slope>=0 and b+(b-T*a)*k-slope*loss-lam*a*a/9-Q(".04")*a+c*c/8<goal:return
  if i>59:raise ArithmeticError([l,h,a,c,u,v,i])
  ds=(h-l,3*(c-a),v-u)
  if max(ds)==ds[0]:
   m=(l+h)/2
   rec(l,m,a,c,u,v,i+1,kind);rec(m,h,a,c,u,v,i+1,kind)
  elif max(ds)==ds[1]:
   m=(a+c)/2
   rec(l,h,a,m,u,v,i+1,kind);rec(l,h,m,c,u,v,i+1,kind)
  else:
   m=(u+v)/2
   rec(l,h,a,c,u,m,i+1,kind);rec(l,h,a,c,m,v,i+1,kind)
 for k in range(3):rec(Q(0),Q(2 if k else 0),Q(0),b/T,Q(0),Q(2 if k==2 else 0),0,k)
 print('PASS H coefficient',x,'budget',b,'boxes',n)
if __name__=='__main__':
 q=Q('.885')
 assert q==Q('.6')+Q('.285')
 verify(q,q*Q('.18'),Q('.285'),Q('.1727'),Q('.60'))
