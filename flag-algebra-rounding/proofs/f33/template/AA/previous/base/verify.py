"""Certificate of optimization over 5-part templates and exact lower bound for F33."""
from exact import *
import numpy as np
from math import comb
S=10**14; n=(6,6,6,9)
def B(r,s,d):return [Q(comb(d-r-s,i-r),comb(d,i))if r<=i<=d-s else Q(0) for i in range(d+1)]
def init(eq,enriched):
 out=np.zeros(tuple(j+1 for j in n),dtype=object)
 for(t,e,f),v in family(enriched).items():
  a,b,c,d,r=map(t.count,parts)
  if not eq and d:continue
  T=Q(360*v,2**(c+d) if eq else 1)
  for i,j,k in [(a,6-a,6),(c+d,b+r,6),(b,r,6),(e,f,9)]:
   T=np.multiply.outer(T,B(i,j,k))
  out+=T
 assert max(out.ravel()) < 4
 return np.array([[(u*S).__floor__(),(u*S).__ceil__()] for u in out.ravel()],dtype=np.int64).reshape(out.shape+(2,))
def split(m,i):
 a=m.swapaxes(i,0); l=np.empty_like(a);r=np.empty_like(a)
 for j in range(n[i]+1):
  l[j]=a[0];r[n[i]-j]=a[-1]
  if j<n[i]:
   a=a[1:]+a[:-1];a[...,1]+=1;a>>=1
 return l.swapaxes(i,0),r.swapaxes(i,0)
goal=7596232536140
def diff(m,i):
 t=m.swapaxes(i,0);return (t[1:]-t[:-1,...,::-1]).swapaxes(0,i)
def strict(m,h):
 # bound -D2f from below by 1/100 I using interval determinant
 import itertools
 lo=np.zeros((4,4),dtype=object);hi=lo.copy()
 for i in range(4):
  for j in range(4):
   v=diff(diff(m,i),j)
   scale=Q(n[i]*(n[j]-(i==j))*2**(2*h),S)
   lo[i,j]=-int(v[...,1].max())*scale-Q(i==j,100); hi[i,j]=-int(v[...,0].min())*scale-Q(i==j,100)
 assert np.all(lo<=hi)
 for k in range(1,5):
  lb=0
  for p in itertools.permutations(range(k)):
   a=b=(-1)**sum(p[i]>p[j]for i in range(k) for j in range(i+1,k))
   for i,j in enumerate(p):
    T=[x*y for x in (a,b) for y in (lo[i,j],hi[i,j])];a,b=min(T),max(T)
   lb+=a
  if lb<=0: return False
  print('minor',k,'>',float(lb))
 return True
def main(enriched):
 x0=evaluate(enriched)
 goal=7596419268663 if enriched else 7596232536140
 cnt=Counter()
 for eq in (0,1):
  root=init(eq,enriched)
  def visit(m,h,x):
   cnt[h]+=1
   if m[...,1].max()<goal:return
   if eq and h>=32 and not h%4 and all(int(v*2**(h//4))==s for v,s in zip(x0,x)):
    if strict(m,h//4):
     print('strict box',h//4,x);cnt[-1]+=1;return
   assert h<90,(h,x)
   i=h%4
   for j,v in enumerate(split(m,i)):
    y=x[:];y[i]=2*y[i]+j
    visit(v,h+1,y)
  visit(root,0,[0]*4)
  print('eq',eq,'nodes',sum(cnt.values()),'depth',max(cnt),flush=True)
 assert cnt[-1]==1
if __name__=='__main__':checkE();main(False);main(True)
