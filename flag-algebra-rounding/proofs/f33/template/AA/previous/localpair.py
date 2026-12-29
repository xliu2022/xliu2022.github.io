"""Check pair variations and the centered-density expansion at the candidate."""
from rootbound import *
import math,gzip
from collections import defaultdict
from itertools import combinations_with_replacement as CR
if not __debug__:raise ValueError("Use without -O")
def support():
 # Work on E in the original colours, so that twins are independent.
 from itertools import combinations
 def ok(n,fn):
  rows=[tuple(j for j in range(n)if i!=j and fn(i,j)) for i in range(n)]
  keys=list(dict.fromkeys(rows))
  if len(keys)>8:return False
  ids=[rows.index(u)for u in keys]
  def visit(T):
   k=len(T)
   if k==len(keys):return True
   for j in range(4,12):
    if j in T:continue
    if all(kernel(t,j)==int(ids[r] in keys[k]) for r,t in enumerate(T)) and visit(T+[j]):return True
   return False
  return visit([])
 raw=gzip.decompress((Path(__file__).resolve().parent/'weighted/slacks.gz').read_bytes()).splitlines()
 zero=0
 for row in raw:
  name,v=row.split()
  if int(v):continue
  def comp(i,j):
   if i>j:i,j=j,i
   z=j*(j-1)//2+i
   return not (name[1+z//6]-63)&(32>>(z%6))
  assert ok(8,comp)
  zero+=1
 assert len(raw)==12346 and zero==99
 legal={sum(kernel(i,j)<<(j-4) for j in range(4,12))for i in range(4,12)}
 assert len(legal)==8 and min((u^v).bit_count()for u,v in C(legal,2))>=2
 count=Counter()
 for m in range(256):
  def supported(T):
   def link(i,j):
    if i and j:return kernel(T[i-1],T[j-1])
    return (m>>(T[i+j-1]-4))&1
   return ok(len(T)+1,link)
  size=next((k for k in range(1,8)if any(not supported(T)for T in C(range(4,12),k))),0)
  count[size]+=1
  assert (m in legal)==(size==0)
 print('PASS support at zero slack',zero,'one-row obstruction counts',count,flush=True)
def scaled(x,S):
 v=int(x*S);assert v==x*S;return v
D=24*N*N
weights=list(map(lambda t:scaled(t,D),wt12))
B=[[scaled(kernel(i,j),N)for j in range(12)]for i in range(12)]
def pairdata():
 # Record the list of requirements imposed by a pair of labelled roles
 # on the remaining four cells. The pair is first forced present or absent.
 out=Counter()
 L=list(range(12))
 for i,j in permutations(range(6),2):
  J=[l for l in range(6)if l not in (i,j)]
  pairlist=[(u,v,adj(J[u],J[v]))for u,v in C(range(4),2)]
  req=[int(adj(i,k))+2*int(adj(j,k))for k in J]
  for P in product(L,repeat=4):
   val=12
   for u,v,h in pairlist:
    r=B[P[u]][P[v]];val*=r if h else (N-r)
    if not val:break
   if val:
    t=tuple(sorted(zip(P,req)))
    out[adj(i,j),t]+=val*prod(weights[k]for k in P)
 return out
def score(i,j,data):
 # If two roots are both A or both B, the shared success t is the variable.
 P=[[0]*5 for _ in range(2)]
 for (r,T),val in data.items():
  c=[val]
  for k,m in T:
   if i==j and i<=1 and k==1-i:
    g=B[0][1]
    a,b=[(N-2*g,N),(g,-N),(g,-N),(0,N)][m]
    c=[a*u+b*v for u,v in zip(c+[0],[0]+c)]
   else:
    a=B[i][k] if m&1 else N-B[i][k]
    b=B[j][k] if m&2 else N-B[j][k]
    if a*b==0:c=[];break
    assert a==N or b==N
    c=[t*(a*b//N) for t in c]
  for z,q in enumerate(c):P[int(r)][z]+=q
 return [[Q(t,D**4*N**10)for t in y]for y in P]
def shift(F,x):
 return [sum(u*comb(i,j)*x**(i-j)for i,u in enumerate(F)if i>=j) for j in range(len(F))]
def values(F,l,h):
 d=len(F)-1
 G=shift(F,Q(str(l)))
 return [sum(G[k]*(Q(str(h))-Q(str(l)))**k*Q(comb(j,k),comb(d,k))for k in range(j+1))for j in range(d+1)]
def pair():
 data=pairdata()
 print('records',len(data),flush=True)
 mi=1
 for i,j in CR(range(12),2):
  if (i,j)==(0,1):continue
  F,G=score(i,j,data)
  gap=[u-v for u,v in zip(G,F)]
  if i==j==0:
   print('AA',list(map(float,F)),list(map(float,G)))
   P=shift(G,p*p)
   assert max(values([i*(i-1)*u for i,u in enumerate(G)if i>=2],'.1','.552'))<Q('-.15001')
   assert min(values(gap,'.29','.32'))>Q('.02501')
   assert max(values(F,'.1','.552'))<Q('.03399')
   assert P[0]>Q('.04101') and abs(P[1])<Q('.00199')
  elif i==j==1:
   assert max(values(gap,'.1','.552'))<Q('-.00401')
   print('BB',list(map(float,F)),list(map(float,G)))
  else:
   assert all(g==0 for g in gap[1:])
   good=gap[0]*(2*kernel(i,j)-1)
   mi=min(mi,good)
   assert good>Q('.000016'),(i,j,float(good))
 print('PASS 75 deterministic pairs, minimum margin',float(mi))
 return P
def high(P):
 # Expand AB around the edge mean. Every retained term has minimum degree at
 # least two or is a star with two edges.
 tab=Counter()
 for L in product(range(5),repeat=6):
  z=360
  J=[]
  for i,j in C(range(6),2):
   l,h=L[i],L[j]
   if {l,h}=={0,1}:J.append((i,j)if l==0 else (j,i))
   elif not adj(i,j)==(kernel(l,h)if l<4 or h<4 else 0):break
  else:
   if not J:continue
   coeff=360*prod(wt[l]for l in L)
   for m in range(1<<len(J)):
    A=Counter();B=Counter();k=0;u=coeff
    for r,(i,j)in enumerate(J):
     if m>>r&1:
      A[i]+=1;B[j]+=1;k+=1;u*=1 if adj(i,j) else -1
     else:u*=p if adj(i,j)else 1-p
    if k==2 and (len(A)==1 or len(B)==1) or k and min(A.values())>=2 and min(B.values())>=2:
     tab[len(A),len(B),k]+=u
 print({t:float(v)for t,v in sorted(tab.items())})
 for k in range(2,5):assert 15*a*a*P[k]==tab[2,k,2*k]
 assert tab[3,2,6]<Q('-.10801') and abs(tab[3,3,9])<Q('.30499')
 assert tab[2,1,2]<Q('-.00101') and tab[1,2,2]<Q('-.16001')
 assert Q('.306')*Q('.56')**3<Q('.1')
 assert set(tab)=={(2,1,2),(1,2,2),(2,2,4),(2,3,6),(2,4,8),(3,2,6)}|{(3,3,j)for j in range(6,10)}
 print('PASS centered expansion')
if __name__=='__main__':
 support()
 high(pair())

