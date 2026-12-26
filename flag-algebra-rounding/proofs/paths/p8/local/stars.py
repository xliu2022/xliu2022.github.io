"""Bound the charge to one centre, including the missing transverse paths."""
from envelope import *
import sys
def comps(k,n):
 if n==1:yield (k,);return
 for a in range(k+1):
  for r in comps(k-a,n-1):yield (a,)+r
def tri():
 # Three cross disagreements, any number of clean witnesses.
 seen={}
 for j in range(1,5):
  for (f,(k,)),r in profiles(j,'S').items():
   if k in (0,j) or f[1]==adj(0,k,9) or f[2]==adj(j,k,9):continue
   seen[j,k]=r
 assert set(seen)=={(1,8),(1,2),(2,1)}
 return [sum(Q(caps(c)[i],num(c)) for c,d in seen[1,8])for i in range(len(BETA))]
def charges():
 # Group by error monomial. Use an order-10 Bernstein coefficient in the free coordinate.
 table=defaultdict(list)
 for c,d in vectors(9):
  b=tuple((c[i]-d[i] if i in (1,8) else d[i])for i in range(1,9))
  if sum(b)<2:continue
  r=tuple(x-y for x,y in zip(c,(0,)+b))
  assert sum(r)>0
  p=0;w=coeff(c,d)
  for i,t in enumerate(c):
   if t<2 or t==7:continue
   assert d[i]==1
   e=c[(i+1)%9]+c[(i-1)%9]
   if t==2:
    assert not p and e<=1
    p=(i+1)*(-1 if e else 1)
   else:
    assert not e
    w/=2
  table[b].append((caps(r),c[0],d[0],p,w))
 out={}
 for b,lines in sorted(table.items()):
  rows=[]
  for j in range(11):
   A=[[Q(0)]*len(BETA) for i in range(19)]
   for h,c,d,i,w in lines:
    t=w*perm(j,d)*perm(10-j,c-d)/perm(10,c)
    for u,m in enumerate(h): A[i][u]+=t*m
   rows.append([A[0][u]+sum(max(A[i][u],A[-i][u])for i in range(1,10)) for u in range(len(BETA))])
  out[b]=[ceil(max(vals))for vals in zip(*rows)]
 return out
def main():
 factor=Q(27,100)
 n=13
 I=np.asarray(list(comps(n,8)),dtype='int64')
 assert len(I)==comb(n+7,7) and np.all(I.sum(1)==n)
 B=[pair_case(j,'B')for j in range(1,5)]
 assert B[1]==json.loads((here/'caps.json').read_text())['B']
 assert all(x<=y for row in B for x,y in zip(row,B[1]))
 F=charges()
 triangle=tri()
 dist=lambda i:min(i+1,8-i)
 pol=defaultdict(lambda:[0]*len(BETA))
 def inc(b,row,t):
  w=Q(1000000)*t/perm(n,sum(b))
  for u,x in enumerate(row):pol[b][u]+=ceil(w*x)
 for b,row in F.items():inc(b,row,factor**(sum(b)-2))
 for i in range(8):
  e=tuple(int(i==j) for j in range(8))
  inc(e,[x-y for x,y in zip(B[dist(i)-1],B[1])],1/(2*factor))
  for j in range(i+1,8):
   b=tuple(int(k==i or k==j)for k in range(8))
   # A pair of incident errors destroys at most six choices, with five other labels.
   inc(b,cap(5,5),Q(6))
   if (i,j)==(0,7):inc(b,triangle,Q(1))
 C=np.zeros((len(I),len(BETA)),dtype='i8')
 bound=0
 for b,row in pol.items():
  a=np.ones(len(I),dtype='i8')
  for j,m in enumerate(b):
   for h in range(m):a*=I[:,j]-h
  assert min(a)>=0 and max(a)<=perm(n,sum(b))
  bound+=int(max(a))*max(map(abs,row));assert bound<2**62
  C+=a[:,None]*np.array(row,dtype='i8')
 value=[ceil(Q(int(v),1000000))for v in C.max(0)]
 print('simplex',n,'indices',len(I),'monomials',len(pol),'accumulator bound',bound)
 print('offset',factor,'beta cap maximizing index')
 for j,v in enumerate(value):print(BETA[j],v,*I[C[:,j].argmax()])
 if '--write' in sys.argv:(here/'stars.json').write_text(json.dumps(value)+'\n')
 assert value==json.loads((here/'stars.json').read_text())
if __name__=='__main__':main()
