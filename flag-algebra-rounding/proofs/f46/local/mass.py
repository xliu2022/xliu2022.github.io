"""Invariant degree-eight sum of squares for imbalanced weights on L(K8).
For each orbit of degree-six monomials place a centered 28-row Gram matrix.
Sum over the group and compare orbit sums of coefficients.
"""
import os,sys
from pathlib import Path
sys.path.insert(0,os.environ['R']+'/src')
from weights8 import *


D=Path(os.environ['D'])/'mass'
W=Path(os.environ['W'])/'mass'
EE=list(C(range(8),2))
def generate(words=False):
 a={()}
 for k in range(8):
  a={key(t+(e,)) for t in a for e in C(range(min(8,nv(t)+2)),2)}
  if k==5:alphas=sorted(a)
  print(k+1,len(a),flush=True)
 a=sorted(a);idx={m:i for i,m in enumerate(a)}
 def mult(m):return factorial(len(m))//prod(factorial(r) for r in Counter(m).values())*(40320//(factorial(8-nv(m))*form(m)[1]))
 def stats(m):
  return len(set(m))==1,(len(set(m))==6 and frozenset((a,b) for a,b in C(range(6),2)if set(m[a])&set(m[b]))in F)
 def terms(m):
  h=t=u=0
  for i,j in C(range(8),2):
   r,s=stats(m[:i]+m[i+1:j]+m[j+1:])
   h+=r;t+=s;u+=s and m[i]==m[j]
  return [mult(m),28-h,t,u]
 rhs=np.array([terms(m)for m in a],dtype='i8')
 assert rhs[:,0].sum()==28**8 and rhs[:,0]@rhs[:,2]==28*720*40320*28**2
 lookup=np.empty((len(alphas),28,28),'i')
 for n,t in enumerate(alphas):
  for i in range(28):
   for j in range(i+1):
    lookup[n,i,j]=lookup[n,j,i]=idx[key(t+(EE[i],EE[j]))]
 weight=np.array([mult(m)for m in alphas])
 print('done',len(a),len(alphas),rhs.sum(0),lookup.min(),lookup.max(),flush=True)
 tables=dict(lookup=lookup,rhs=rhs,weight=weight)
 if words:return tables,a,alphas
 return tables
