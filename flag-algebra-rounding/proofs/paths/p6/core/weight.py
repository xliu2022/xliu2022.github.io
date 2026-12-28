"""Rational checks for the mass polynomial. The files contain integer square factors only."""
from prism import *
from itertools import combinations_with_replacement as cwr
from math import factorial as fact
import multiprocessing,os
folder=here.parent/'exact'
def radial_data(r,k,c):
 perms=[[(i//5^f)*5+(d*i+j)%5 for i in range(10)] for f in (0,1) for d in (1,-1) for j in range(5)]
 assert len(set(map(tuple,perms)))==20
 def orb(c):return {tuple(sorted(p[i]for i in c))for p in perms}
 mon=[list(cwr(range(10),d))for d in range(7)]
 idx={};rep=[];sizes=[]
 for s in sum(mon[2:],[]):
  if s in idx:continue
  o=orb(s)
  for x in o:idx[x]=len(rep)
  rep.append(s);sizes.append(len(o))
 def ix(x):return idx[tuple(sorted(x))]
 t=[Q()for _ in rep]
 for d in range(2,7):
  for i in range(10):t[ix((i,)*d)]-=Q(60,999990)*comb(6,d)*r**(d-2)
  for h in H:
   for x in combinations(h,d):t[ix(x)]-=r**(d-2)
 for i in range(10):t[ix((i,i))]+=c
 for h in H:
  for x in combinations(h,2):t[ix(x)]+=k*Q(100,209)
 bs=[]
 for n,fns in [(3,[((),Q(1))]),(2,[((),Q(1))]+[((i,i),Q(-1))for i in range(10)])]+[(2,[((),Q(1)),((0,),r),((j,),r),((0,j),r*r)])for j in (1,2,5,6,7)]+[(2,[((),Q(1)),((0,),r)])]:
  m=sum(mon[1:n+1],[])
  bs.append([(np.array([[ix(x+y+z) for x in m]for y in m]),a)for z,a in fns])
 mult=np.array([[ix(x+(i,))for i in range(10)]for x in sum(mon[1:6],[]) if x==min(orb(x))])
 return t,bs,mult,sizes
def radial(path):
 if not __debug__:raise RuntimeError("assertions required")
 z=np.load(path)
 r=Q(str(z['r']));k=Q(str(z['k']))
 t,bs,h,sizes=radial_data(r,k,Q(str(z['c'])))
 assert z['h'].dtype==np.int64 and z['h'].shape==(len(h),)
 for i,g in enumerate(bs):
  f=z['b'+str(i)]
  assert f.dtype==np.int64 and f.shape[0]==len(g[0][0])
  A=f.astype(object)@f.astype(object).T
  for I,a in g:
   vec=np.zeros(len(t),dtype=object)
   np.add.at(vec,I,A)
   for j,b in enumerate(vec):t[j]-=a*Q(int(b),10**20)
 for v,ids in zip(z['h'],h):
  for i in ids:t[i]-=Q(int(v),10**10)
 err=sum(map(abs,t))
 print('radial',r,k,float(err),flush=True)
 assert err<Q(1,1000)
 return r,k,Q(str(z["c"]))+Q(1,1000)
def m(c):return fact(len(c))//prod(fact(k)for k in Counter(c).values())
def full_data(k,r):
 perms=[[(i//5^f)*5+(sg*i+j)%5 for i in range(10)]for f in (0,1)for sg in (1,-1)for j in range(5)]
 assert len(set(map(tuple,perms)))==20
 def orbit(c):return {tuple(sorted(p[i]for i in c))for p in perms}
 idx={};orbs=[];target=[];size=[];mm=[]
 for c in cwr(range(10),6):
  if c in idx:continue
  C=orbit(c)
  for x in C:idx[x]=len(target)
  orbs.append(c);size.append(len(C));mm.append(m(c))
  assert all((x in H)==(c in H) for x in C)
  # s=sum variables, T=sum squares. homogeneous
  # target = 60/999990*(s^6-sum sixth powers)-E
  #        -k/10^6*(100*T - 10*s^2)*(s^2-T)*s^2
  t2=t4=0
  for i in range(10):
   if c.count(i)<2:continue
   d=list(c);d.remove(i);d.remove(i)
   t2+=m(d)
   for j in range(10):
    if d.count(j)<2:continue
    e=d.copy();e.remove(j);e.remove(j)
    t4+=m(e)
  v=Q(60,999990)*(m(c)-(len(set(c))==1))-int(c in H)-Q(k,10**6*r)*((100*r+2000)*t2-10000*t4-(10*r+100)*m(c))
  target.append(v*len(C))
 blocks=[]
 for d in (0,2,4):
  for c in combinations(range(10),d):
   if min(orbit(c))!=c:continue
   mons=[x for x in cwr(range(10),3-d//2)if r<90 or d or len(set(x))>1]
   I=np.array([[idx[tuple(sorted(c+x+y))]for y in mons]for x in mons])
   blocks.append((c,mons,I,len(orbit(c))))
 return target,blocks,orbs,np.array(size),np.array(mm)
def full(path):
 if not __debug__:raise RuntimeError("assertions required")
 z=np.load(path);k=Q(str(z['k']))
 assert z["r"].dtype==np.int64 and z["r"].shape==()
 r=int(z["r"]);target,blocks,orbs,sz,mm=full_data(k,r)
 approx=[0]*len(target)
 for i,(c,mons,I,mul) in enumerate(blocks):
  a=z['a'+str(i)]
  assert a.shape[0]==len(I) and a.dtype==np.int64
  for j,v in zip(I.flat,(a.astype(object)@a.astype(object).T).flat):
   approx[j]+=mul*int(v)
 a=[(v-Q(u,10**24))*10**6/int(s*d) for u,v,s,d in zip(approx,target,sz,mm)]
 assert all(a[i]==0 for i,c in enumerate(orbs) if len(set(c))==1)
 print('simplex',k,'error',float(min(a)),float(max(a)),orbs[a.index(min(a))])
 assert k==Q(3,25) and r==90 and min(a)>-Q(1,10**6)

def run():
 full(folder/'simplex.npz')
 names=sorted((folder/'radial').glob('*.npz'))
 with multiprocessing.get_context('fork').Pool(int(os.getenv('P6_WORKERS','8')))as p:
  ss=p.map(radial,names)
 assert len(ss)==18 and all(k>=0 and r>0 for r,k,c in ss)
 print('PASS all',len(names),'radial certificates and simplex certificate',flush=True)
 return {n.name:item for n,item in zip(names,ss)}
if __name__=='__main__':run()
