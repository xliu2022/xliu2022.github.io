"""Independent enumeration and rational LDL, no NumPy or SDP solver."""
from fractions import Fraction as Q
from itertools import combinations,product,permutations
from pathlib import Path
import json
if not __debug__:raise RuntimeError('Need assertions')
def edges(n):return [(i,j)for j in range(n)for i in range(j)]
idx={p:k for k,p in enumerate(edges(6))}
def pairs(v):return [idx[tuple(sorted((v[i],v[j])))]for i,j in edges(len(v))]
def pack(code,order):return sum(((code>>i)&1)<<j for j,i in enumerate(order))
def tables(n,rooted=False):
 out={}
 r0=int(rooted)
 for code in range(1<<len(edges(n))):
  if code in out:continue
  for tail in permutations(range(r0,n)):
   out[pack(code,pairs(tuple(range(r0))+tail))]=code
 return out
def match(n):
 return {sum((row[i]^row[j])<<r for r,(i,j)in enumerate(edges(n))) for row in product((0,1),repeat=n)}
def ldl(A):
 n=len(A)
 assert all(len(row)==n for row in A)
 D=[]
 rows=[]
 for i in range(n):
  row=[]
  for j in range(i+1):
   assert A[i][j]==A[j][i]
   val=A[i][j]-sum(q*r*s for q,r,s in zip(row,rows[j]if i!=j else row,D))
   if i!=j:row.append(val/D[j])
   else:
    assert val>0
    D.append(val);row.append(Q(1))
  rows.append(row)
def parse(h):
 param,S,Z,*R=json.loads(Path(__file__).with_name(f'm{h}.json').read_text())
 assert param==[[335,680,0,710,500,95],[335,680,780,720,550,105]][h] and S==10**10
 assert min(Z)>=0 and len(Z)==170
 k=0
 grams={}
 for r in [0,2,4]:
  n=(6+r)//2; size=1<<len(edges(r))
  for F in sorted(set(tables(r).values())):
   G=[[Q(2*i)for i in row]for row in R[k]]
   if k==0:G[2][2]+=[-1,4][h]
   if k==1:
    G[14][14]+=[-1,0][h]
    G[18][18]+=[4,-2][h]
   ldl(G)
   dim=2**(len(edges(n))-len(edges(r)))
   support=[i for i in range(dim)if i*size+F in match(n)]
   if support:
    a=support[0]
    for row in G:row.insert(a,-sum(row[i-1]for i in support[1:]))
    G.insert(a,[-sum(G[i-1][j]for i in support[1:]) for j in range(dim)])
   assert len(G)==dim and all(len(row)==dim for row in G)
   grams[r,F]=[[int(v)for v in row]for row in G]
   k+=1
 assert k==14 and len(R)==k
 return param,S,[2*i for i in Z],grams
def main():
 data=[parse(i)for i in range(2)]
 five=tables(5,True)
 rid={r:k for k,r in enumerate(sorted(set(five.values())-match(5)))}
 assert len(rid)==85
 ids=tables(6)
 assert len(set(ids.values()))==156
 C=[tables(n)for n in [2,3,4,5]]+[ids]
 H=sum(1<<idx[p]for p in [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3)])
 targets=[d[code]for code,d in zip([0,3,3,H,H],C)]
 minimum=[10**29]*2
 for labeled,rep in ids.items():
  if labeled!=rep:continue
  totals=[0,0]
  for p in permutations(range(6)):
   g=pack(rep,pairs(p));g5=g&1023
   patterns=[int(d[g&(len(d)-1)]==t)for t,d in zip(targets,C)]
   root=rid.get(five[g5])
   terms=[]
   for r in [0,2,4]:
    span=(6+r)//2;size=1<<len(edges(r))
    f=g%size
    if (r,f) in data[0][-1]:
     left=(g%(1<<len(edges(span))))//size
     right=pack(rep,pairs(p[:r]+p[span:]))//size
     terms.append((r,f,left,right))
   for h,(param,S,Z,grams)in enumerate(data):
    lo,hi,a,b,c,d=param
    rem=2*S*(750+a//2-sum(i*j for i,j in zip([a,1000,b,c,d],patterns)))
    if root is not None:
     bit=1000*((g>>10)&1)
     rem-=(bit-lo)*Z[root]+(hi-bit)*Z[root+85]
    rem-=1000*sum(grams[r,f][i][j]for r,f,i,j in terms)
    totals[h]+=rem
  if rep in match(6):assert totals==[0,0]
  else:
   assert min(totals)>0
   minimum=[min(i,j)for i,j in zip(minimum,totals)]
 print('PASS independent rational LDL and 156 x 720 direct permutations',*[Q(i,2000*720*10**10)for i in minimum])
if __name__=='__main__':main()
