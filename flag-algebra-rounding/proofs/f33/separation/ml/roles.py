"""Check the charged roles against all assignments in the ML proof."""
from itertools import product,combinations
from pathlib import Path
import re
if not __debug__:raise SystemExit("assertions required")
def e(i,j):
 return ''.join(map(str,sorted((i,j)))) in '01 02 04 05 12 15'.split()
pairs=list(combinations(range(6),2))
def feasible(s):
 return not any({s[i],s[j]}=={'M','A'} and not e(i,j) for i,j in pairs)
def gain(s):
 return any({s[i],s[j]}=={'M','L'} and e(i,j) for i,j in pairs)
def missing(s):
 return any(s[i]==s[j]=='A' and not e(i,j) for i,j in pairs)
wanted={s for s in map(''.join,product('AML',repeat=6)) if 'A'in s and s[2]<=s[5] and feasible(s) and gain(s)}
doc=(Path(__file__).with_name('roles.txt')).read_text()
rows=re.findall(r'^\| ([AML]{6}) \|([0-5])([0-5])\|([^|]+)\|',doc,re.M)
assert len(rows)==len(wanted)-1==26
seen={'AMALLL'}
for k,(s,x,y,r)in enumerate(rows):
 x,y=int(x),int(y)
 assert s not in seen and s in wanted and e(x,y) and s[x]+s[y]=='ML'
 assert missing(s)==(k<8)
 seen.add(s)
 if k>=8:
  i=int(r)
  assert s[i]=='A' and e(i,x) and e(i,y)==(k>=11)
 assert s[3]=='L'
assert seen==wanted
for s in ('AMMLLM','AAMLLM'):
 assert feasible(s) and not gain(s)
print('PASS all 729 assignments, 27 charged types involving A without AM nonedges')

from fractions import Fraction as F

def amounts(decimals):
 return list(map(F,decimals.split()))

def cross(s,i,j,X,Y):
 return {s[i],s[j]}=={X,Y}

def extra(s):
 return [(i,j) for i,j in pairs if cross(s,i,j,'A','M') and not e(i,j)]

def charge(s):
 return [(i,j) if s[i]=='M' else (j,i) for i,j in pairs if cross(s,i,j,'M','L') and e(i,j)]

def triangle(s):
 return any(s[i]==s[j]==s[k]=='M' and e(i,j) and e(j,k) and e(k,i)
            for i,j,k in combinations(range(6),3))

special=dict(item.split('/') for item in '''
AMLMLM/12 AMLMMM/12 MAMMLM/04 AMALML/15 MAALLM/04 MALLMM/02
ALLLAM/51 LAALLM/50 LLALML/40 LALLML/40 LLLAML/40
ALLMLM/51 ALLMMM/51 LALMLM/50 ALALLM/51'''.split())
more={s for s in map(''.join,product('AML',repeat=6))
      if s[2]<=s[5] and extra(s) and charge(s) and not triangle(s)}
assert len(more)==226 and len(special)==15
for s,xy in special.items():assert s in more and tuple(map(int,xy)) in charge(s)

h,g,A,P,n,m,t,a,l,v=amounts('.01750 .00640 .00530 .00043 .223 .232 .394 .26325 .415 .25')
def cost(s,x,y,Y):
 # x,y are the charged M,L positions. First expose one compulsory missing AM pair.
 def pay(i,taken):
  if s[i]=='A':z=v if e(i,y) else a
  if s[i]=='M':z=min(n if e(i,x) else m,h if e(i,y) else t)
  if s[i]=='L':z=min(g if e(i,x) else l,Y if e(i,y) else l)
  for j in taken:
   edge={'ML':g,'LM':h,'MM':n,'LL':v}
   nonedge={'AA':A,'AM':A,'MA':g,'AL':F('.23')}
   z=min(z,(edge if e(j,i) else nonedge).get(s[j]+s[i],1))
  return z
 def finish(taken):
  if len(taken)==6:return 1
  return min(pay(i,taken)*finish(taken+(i,)) for i in range(6) if i not in taken)
 def anchored(i,j):
  if x in (i,j):return g*finish((x,y,i+j-x))
  return P*finish((x,y,i,j))
 return (1+(s[2]!=s[5]))*min(anchored(i,j) for i,j in extra(s))

# Fix a single charged edge in each of the remaining assignments before using either y-range.
assignment={}
for s in sorted(more-special.keys()):
 _,i,j=min((cost(s,i,j,v),i,j) for i,j in charge(s))
 assignment[s]=(i,j)
for Y,cap in [amounts('.25 .000117'),amounts('.06 .000060')]:
 subtotal=sum(cost(s,i,j,Y) for s,(i,j) in assignment.items())
 assert subtotal<cap
 print('PASS',len(assignment),'extra types, y <=',Y,'sum',subtotal,'<',cap)
# Check constants in the h4 transfer and in the explicit loss estimates.
amin,tmin,d0,x0,xc,bad=amounts('.22825 .35689 .002 .16816 .295 .012')
z,p,w=amounts('.018 .31 .19')
assert 2*F('.27')-bad-2*A>p+w
assert 2*F('.119')-bad-2*h>w
assert 2*(amin+tmin-bad-F('.45'))-bad-2*g>z
assert 2*F('.293')-bad-2*h>z+w
assert 2*(F('.1433')-bad)-bad-2*g>w
assert z*amin>=2*d0 and w*w*amin>=4*d0 and (xc-x0)**2<=p*amin**2
assert 12*(xc-x0)**2>=l-F('.23') and 48*(F('.23')-x0)>=1
assert 2*t*A*12*d0*a**2<F('.000008')
j=F('.009')
assert 2*F('.592')*j*(n*g+P)+j*(n*n*g+j*P)<F('.000026')
assert 2*(F('.592')+F('.23'))<=F('1.65')
assert F('.69')+v/4<F('.76') and F('.23')**2/2==F('.02645')
assert v+4*g<tmin and a*a/4+a*t < F('.46')*(F('.4086')+tmin)
s=F('.1433')
assert (l+s*(2*t-s)/(2*(s-h)))/2 < 2*xc-F('.19')
assert 1-a-t-F(".23")>=2*x0-xc
assert 1-amin-tmin<l and n+j<=m and 1-F('.4086')<F('.592')
assert F('4.34782608695')*F('.23')<=1
print('PASS h4 and explicit estimates')
