"""Prove that the sublevel set of L_a at 10^-8 lies inside each specified ball."""
from fractions import Fraction as R
from itertools import combinations,permutations,combinations_with_replacement
from math import gcd
import sys
E={tuple(sorted(int(t)-1 for t in key))for key in
       '124 137 156 235 267 346 457 126 134 157 237 245 356 467'.split()}
def gen():
 seen=set()
 for p in permutations(range(7)):
    f=tuple((a,b,c)for a,b,c in combinations(range(7),3)if tuple(sorted((p[a],p[b],p[c]))) in E)
    if f not in seen:
        seen.add(f)
        yield f
F=list(gen())
assert len(F)==120
U=range(7)
H=list(combinations_with_replacement(U,3))
def key(i,j,k):
 return tuple(sorted((i,j,k)))
def gen_forms():
 forms=set()
 for f in F:
    a=[p for e in f for p in permutations(e)]
    forms.add(tuple(sum(x<=i and y<=j and z<=k for x,y,z in a) for i,j,k in H))
 return forms
forms=gen_forms()
def step(b,i,j,s,t,h):
 out=b.copy()
 for triple in H:
   if h not in triple:continue
   m=triple.count(h);q=tuple(k for k in triple if k!=h)
   if m==1:w=s*b[key(i,*q)]+t*b[key(j,*q)]
   elif m==2:w=s*s*b[key(i,i,*q)]+2*s*t*b[key(i,j,*q)]+t*t*b[key(j,j,*q)]
   else:w=s**3*b[i,i,i]+3*s*s*t*b[key(i,i,j)]+3*s*t*t*b[key(i,j,j)]+t**3*b[j,j,j]
   out[triple]=w
 return out
def ball(tau,a,radius):
 tau,a,r=map(R,[tau,a,radius])
 assert 0<=a<1 and 0<tau<R(12,49) and 0<r<=1
 lhs=(1-a)*tau+a/4-R(1,10**8)
 den=4*lhs.denominator*a.denominator
 A,B=int(den*lhs),int(den*a/4)
 initial={tuple(A*(i+1)*(j+1)*(k+1)-B*(i+1)-den*v for (i,j,k),v in zip(H,q)) for q in forms}
 active=[v for v in initial if not any(v!=w and all(x>=y for x,y in zip(v,w))for w in initial)]
 W=R(1,7)+r*r
 Q={(i,j,k):3*W.numerator*(i+1)*(j+1)*(k+1)-W.denominator*(i+1)*(k+1+2*(j+1)) for i,j,k in H}
 num=0;dep=0
 def split(b,c,z,d=0):
    nonlocal num,dep
    num+=1;dep=max(dep,d)
    if num>200000 or d>=52:raise ArithmeticError("subdivision budget")
    if min(b.values())>0 or min(c.values())>0:return
    for i in U:
       if b[i,i,i]<=0 and c[i,i,i]<=0:raise ValueError(('outside ball',i,d))
    both=[k for k in H if b[k]<=0 and c[k]<=0]
    if both:
       bad=min(both,key=lambda k:(len(set(k)),R(b[k],z[k[0]]*z[k[1]]*z[k[2]])))
       i,j=sorted(set(bad))[:2]
    else:
       l=max((k for k in H if b[k]<=0),key=lambda k:R(-b[k],c[k]))
       h=min((k for k in H if c[k]<0),key=lambda k:R(b[k],-c[k]),default=None)
       if h is None or -b[l]*(-c[h])<b[h]*c[l]:return
       tests=[(i,j)for i,j in combinations(set(l+h),2)]
       def dist(p):
          i,j=p
          return R(2*c[key(i,i,j)],z[i]**2*z[j])+R(2*c[key(i,j,j)],z[i]*z[j]**2)-R(2*c[i,i,i],z[i]**3)-R(2*c[j,j,j],z[j]**3)
       i,j=max(tests,key=dist)
    g=gcd(z[j],z[i]);s,t=z[j]//g,z[i]//g
    for h in (i,j):
       p=z.copy();p[h]=s*z[i]+t*z[j]
       split(step(b,i,j,s,t,h),step(c,i,j,s,t,h),p,d+1)
 for v in active:split(dict(zip(H,v)),Q,list(range(1,8)))
 print('ball',tau,a,r,'minimal forms',len(active),'nodes',num,'depth',dep,flush=True)
if __name__=='__main__':ball(*sys.argv[1:4])
