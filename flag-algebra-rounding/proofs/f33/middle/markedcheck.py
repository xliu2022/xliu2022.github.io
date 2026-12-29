"""Compute exact upper support for an arbitrary rooted vertex. Standard Python, integers only."""
import sys
from itertools import combinations, permutations
from collections import Counter, defaultdict
from pathlib import Path
from fractions import Fraction
from math import comb
if not __debug__: raise SystemExit("Do not run with -O")
def t(n):return n*(n-1)//2
def pos(i,j):return t(max(i,j))+min(i,j)
def shifts(p):
 return tuple([pos(p[i],p[j])for j in range(len(p))for i in range(j)]+[t(len(p))+i for i in p])
def reorder(x,a):
 return sum((x>>k&1)<<j for j,k in enumerate(a))
def orbits(n,marked):
 out={}
 P=list(map(shifts,permutations(range(n))))
 for h in range(1<<(t(n)+n*marked)):
  if h in out:continue
  for p in P:out[reorder(h,p)]=h
 return out
def fast_maps():
 # 6! orderings tabulated separately for three groups of bits.
 P=list(map(shifts,permutations(range(6))))
 def part(off,length):
  out=[]
  for w in range(1<<length):
   if w==0:out.append([0]*720);continue
   low=w&-w;k=low.bit_length()-1+off
   out.append([u|(1<<p.index(k)) for u,p in zip(out[w-low],P)])
  return out
 return part(0,8),part(8,7),part(15,6)
def verify(path,generate=False):
 c6=orbits(6,False)
 F=c6[sum(1<<pos(i,j) for i,j in [(0,1),(0,2),(0,4),(0,5),(1,2),(1,5)])]
 isF=[int(c6[i]==F)for i in range(1<<15)]
 c2,c3,c4,c5=[orbits(i,True)for i in range(2,6)]
 swap=shifts((0,1,3,2))
 s4=[min(i,reorder(i,swap))for i in range(1024)]
 P=path/'marked.txt'
 mode,ratio=(path/'claim.txt').read_text().split()
 ratio=int(ratio)
 assert mode in ('H','M','L','MH','ML','HM','La','Lb','Ma','Mp','Mg') and 0<ratio<1000000
 print('root class and costs',mode,ratio,'parts per million')
 data=iter(map(int,P.read_text().split()))
 lo,hi=next(data),next(data)
 assert (lo,hi)==dict(H=(770000,1000000),M=(415000,450000),L=(0,250000))[mode[0]]
 print('degree interval',lo,hi,'/ 1000000')
 l=7596419268663
 den=10**24
 assert next(data)==544
 codes=[c5[next(data)] for i in range(544)]
 assert set(codes)==set(c5.values())
 x=[next(data)for i in range(16+1088+4)];assert min(x)>=0
 test=[(x[i]*10**14) for i in range(16)]
 low,high={},{}
 for h,k in enumerate(codes):
  v,w=x[16+h],x[16+544+h]
  low[k]=10**8*(hi*w-lo*v)
  high[k]=10**8*((10**6-lo)*v-(10**6-hi)*w)
 x=x[-4:]
 terms=[[[den*l//10**14+(10**14*a-l)*x[1-d]+(10**14*b-l)*x[3-d] for d in range(2)]for b in range(2)]for a in range(2)]
 R=[{}for _ in range(3)]
 for _ in range(97):
  z,n=next(data),next(data)
  k,r=divmod(z,100000)
  assert k in (0,2,4) and 0<=r<1<<(t(k)+k) and r not in R[k//2] and 0<n<=128
  orbit=len({reorder(r,shifts(p))for p in permutations(range(k))})
  keys=[next(data)for i in range(n)]
  assert len(set(keys))==n
  assert len(set(keys))==n
  A=[[next(data)for j in range(n)]for i in range(n)]
  M={}
  for i,h in enumerate(keys):
   for j in range(i+1):
    l0=keys[j]
    M[l0,h]=M[h,l0]=orbit*sum(a*b for a,b in zip(A[i],A[j]))
  R[k//2][r]=M
 assert next(data,None)is None
 assert list(map(len,R))==[1,6,90]
 A,B,C=fast_maps()
 score=[];count=0;total=0
 for code in sorted(set(c6.values())):
  f=isF[code];vmax=None
  ordinary=[a|b for a,b in zip(A[code&255],B[code>>8])]
  aut=[p for p,g in enumerate(ordinary) if g==code]
  for mark in range(64):
   if any(C[mark][p]<(mark<<15)for p in aut):continue
   count+=1;total+=(720//sum(C[mark][p]==mark<<15 for p in aut))
   sm=0
   for g,m in zip(ordinary,C[mark]):
    u=m>>15;h5=(g&1023)|((u&31)<<10)
    w=isF[h5];d=u>>5
    # positions 0123 induce a cycle, 4 sees all of it, 5 is tested against x
    r=g&63
    if mode in ('Mp','Mg'):
     sm-=ratio*74*10**16
    if mode=='Mp':
     if r in (30,45,51) and 0<(g>>6&15)<15 and 0<(g>>10&15)<15:
      if (u>>4) and (d^(u>>4&1)^(g>>14&1)):
       sm+=100*den
    elif r in (30,45,51) and (g>>6&15)==15:
     adj=g>>10&15
     mid=adj in {30:(3,12),45:(5,10),51:(6,9)}[r]
     high0=(adj==15 and not d)
     mid0=(mid and not d)
     mid1=(mid and d)
     low1=(not mid and adj!=15 and d)
     if mode=='Mg':
      if (g&1) and (u&1)==(u>>1&1):
       sm+=15*den
     else:
      bad={'La':low1 and (g>>14&1),'Lb':low1 and (u>>4&1),'Ma':150*int((g&1) and (u&3)==3),'H':high0 or mid0,'M':high0 or low1,'L':mid1,'MH':high0,'ML':low1,'HM':mid0}[mode]
      sm+=((10000 if mode=='Ma' else 1000000)*int(bad)-ratio)*10**20
    sm+=terms[f][w][d]+(high if d else low)[c5[h5]]
    sm+=test[7-((u&1)*4+d*2+(g>>10&1))]*(w-isF[h5^1024])
    sm+=test[15-((u&1)*4+((u>>1)&1)*2+(g&1))]*(f-isF[g^1])
    i=c3[(g&7)|((u&7)<<3)]
    j=c3[((g>>9)&1)|((g>>12)&6)|(u&56)]
    sm+=R[0][0][i,j]
    r=(g&1)|((u&3)<<1)
    if r in R[1]:
     i=s4[(g&63)|((u&15)<<6)]
     j=s4[(g&1)|((g>>5)&6)|((g>>7)&24)|((g>>9)&32)|((u&3)<<6)|((u&48)<<4)]
     sm+=R[1][r][i,j]
    r=(g&63)|((u&15)<<6)
    if r in R[2]:
     j=(h5&~(960+16384))|((g>>4)&960)|(d<<14)
     sm+=R[2][r][h5,j]
   if vmax is None or sm>vmax:vmax=sm
  score.append(-(-vmax//(720*10**15)))
 assert len(score)==156 and count==5096 and total==2**21
 print('97 blocks, 5096 marked graphs, 2097152 labelled, extrema of psi * 10^9',min(score),max(score))
 if generate:
  (path/'psi.txt').write_text(''.join(str(z)+'\n'for z in score))
 else:
  p=(path/'proof.txt').read_text().splitlines()
  assert p[0].split()==['0','0','0','10','0']
  q,*tail=map(int,p[1].split())
  assert 0<q<=10**10 and tail==score
 print('PASS marked')
if __name__=='__main__':verify(Path(sys.argv[1]),len(sys.argv)>2 and sys.argv[2]=='generate')
