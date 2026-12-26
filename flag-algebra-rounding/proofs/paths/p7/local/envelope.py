"""Rational coefficient bounds for C8 with defects in a P7 sample."""
from profiles import *
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
from functools import lru_cache
import numpy as np
import subprocess,sys,tempfile,json
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent
BETA=[0,2,4,6,8,10,13,16,20,25,30,35,40,50,60,70]
R=10000
@lru_cache(None)
def cap(k,t):  # t = sum c_i^2
 # weighted AM-GM, Cauchy, round sqrt and then product upward
 v=(isqrt((8*t-k*k)*2*10**12)+1)
 return tuple(ceil(R*(1+Q(b*v,400000000*k))**k)for b in BETA)
def caps(c):return cap(sum(c),sum(i*i for i in c))
def together(p):return combined(tuple(sorted((c,y)for c,y in p.items()if y)))
@lru_cache(None)
def combined(p):
 h=10**7
 def high(x):return Q(1+isqrt(x.numerator*h*h//x.denominator),h)
 v=[Q(0)]*8
 out=[Q(0)]*len(BETA)
 for c,t in p:
  for i in range(8):v[i]+=t*(8*c[i]-sum(c))
  r=isqrt(h*h*sum((8*x-sum(c))**2 for x in c))
  for i,(b,g) in enumerate(zip(BETA,caps(c))):out[i]+=t*(g-Q(100*b*r,8*h))
 n=high(sum(x*x for x in v))
 return [a+Q(100*b,8)*n for a,b in zip(out,BETA)]
def pair_case(j,k):
 W=profiles(j,k)
 if k=='B':
  from pair import pairs
  assert len(W)==1 and set(pairs(8,j))==next(iter(W.values()))
 rec=[]
 for key,r in W.items():
  if k in ('B','S'):
   n=16
   for a,b in product(range(n+1),repeat=2):
    p=defaultdict(Q)
    for c,(e,h) in r:
     t=Q(1,num(c))
     for u,d,x in [(c[0],e,a),(c[j],h,b)]:
      t*=Q(comb(x,d)*comb(n-x,u-d),comb(n,u))
     p[c]+=t
    rec.append(together(p))
  else:
   p=defaultdict(Q)
   for c,d in r:p[c]+=Q(1,num(c))
   rec.append(together(p))
 return [ceil(max(x))for x in zip(*rec)]
def run_pair(k):
 a=[pair_case(j,k)for j in range(1,5)]
 print(k,*(row[0]for row in a),flush=True)
 return list(map(max,zip(*a)))
def tensor(k,tmp):
 n=7 if k=='N' else 3
 # coefficient is v/L times product of single-variable vectors
 lines=[]
 def append(c,d,p,mult,phi):
  v=mult*coeff(c,d)
  s=[]
  for a,y in zip(c,d):
   u=min(n,a);w=min(y,u)
   v/=perm(n,u)
   s.extend(perm(j,w)*perm(n-j,u-w)for j in range(n+1))
  if n==7 and not p:
   h=sum(j*j for j in c)
   low=isqrt(10**12*(8*h-36)*2)
   phi=[t-(b*low)//40000 for b,t in zip(BETA,phi)]
  lines.append((p,v,s,phi,c))
 if k=='N':
  for c,d in vectors(8):
   if max(c)==6:continue
   p=[];w=Q(1)
   for i,t in enumerate(c):
    if t<2:continue
    assert d[i]==1
    e=c[(i+1)%8]+c[(i-1)%8]
    if t==2:
     assert e<=1

     p.append((i+1)*(-1 if e else 1))
    else:
     assert not e
     w/=2
   for a in p or [0]:append(c,d,a,w/max(len(p),1),caps(c))
  print("N",len(lines))

 else:
  for j in range(1,5):
   for (f,_),r in sorted(profiles(j,'X').items()):
    # Keep one free vertex with arbitrary adjacencies, omit irrelevant within-group constraints.
    for c,d in sorted(r):append(c,d,4*(j-1)+f[1]*2+f[2],Q(1),caps(c))
 L=lcm(*(v.denominator for p,v,s,g,c in lines))
 with open(tmp/'t','w')as fo:
  print(n,len(lines),len(BETA),L,file=fo)
  for p,v,s,g,c in lines:
   assert (v*L).denominator==1
   print(p,int(v*L),*s,*g,*c,file=fo)

 print('tensor',k,len(lines),'denominator',L,flush=True)
 with open(tmp/'t','rb')as fi:
  ans=list(map(int,subprocess.check_output([tmp/'tensor'],stdin=fi).split()))
 assert len(ans)==len(BETA)
 return ans
def main():
 from multiprocessing import Pool
 cases=['B','S','SS','M','SX']
 with Pool(5)as pool,tempfile.TemporaryDirectory()as t:
  tmp=Path(t)
  work=pool.map_async(run_pair,cases)
  subprocess.run(['g++','-O3','-std=c++17','-fopenmp','-march=native','-ftrapv',here/'tensor.cpp','-o',tmp/'tensor'],check=True)
  C={k:tensor(k,tmp)for k in ('N','X')}
  C.update(zip(cases,work.get()))
 print('beta',*C)
 for i,t in enumerate(BETA):print(t,*(c[i] for c in C.values()))
 data={'beta':BETA,**C}
 if '--write' in sys.argv:(here/'caps.json').write_text(json.dumps(data,indent=1)+'\n')
 assert data==json.loads((here/'caps.json').read_text())
if __name__=='__main__':main()
