"""Integer/rational verification of the weighted low-graph estimate."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations, product
if not __debug__:raise SystemExit("assertions required")
# For a five-vertex graph, fix two disjoint edges and a remaining vertex.
pairs=list(combinations(range(5),2))
edges={(0,1),(0,2),(0,3),(0,4),(1,2),(1,3)} # 3 is leaf 5 of the original diamond
orders=[]
for flip,rev1,rev2 in product(range(2),repeat=3):
 a,b,c,d=rev1,1-rev1,2+rev2,3-rev2
 if flip:a,b,c,d=c,d,a,b
 # (04,12)+3 and (02,13)+4
 orders.extend([(a,c,d,4,b),(a,c,b,d,4)])
assert len(orders)==16
total=0
for G in product([0,1],repeat=10):
 E=dict(zip(pairs,G))
 if E[0,1]*E[2,3]==0:continue
 n=sum(all(E[tuple(sorted((o[i],o[j]))) ]==int((i,j) in edges) for i,j in pairs) for o in orders)
 assert n<=1
 total+=n
assert total==16
print("PASS 256 graphs, at most one of 16 assignments")
def g(x):return Q(15,16)*x**5*(1-x)
def dg(x):return Q(15,16)*x**4*(5-6*x)
def bern(poly):
 n=len(poly)-1
 return [sum(poly[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1))for i in range(n+1)]
def subdiv(b,depth=0):
 if min(b)>0:return 1
 assert depth<28
 tab=[b]
 while len(tab[-1])>1:
    u=tab[-1];tab.append([(a+c)/2 for a,c in zip(u,u[1:])])
 return subdiv([u[0]for u in tab],depth+1)+subdiv([u[-1]for u in tab[::-1]],depth+1)
def run(r,R,F,J):
 # r <= Taylor square coefficient <= R
 l,h,u=map(Q,['.07360928','.07360930','.14'])
 assert l>0 and l<h<u<Q(1,2)
 assert u/(6*(1-u))<Q('0.216')
 # g''' positive, second divided difference increasing both endpoints
 assert g(u)-g(h)-dg(h)*(u-h)<r*(u-h)**2
 c=Q('22.5')*Q('.000346')**2
 A=g(l)-h*dg(h)+r*l*l
 B=dg(l)-2*R*h
 assert A>0 and r>0 and B+2*r*u>0
 assert (B-c-F)**2<4*r*A
 data=[A,(B-c)*u,r*u**2,0,-45*u**4/J]
 leaves=subdiv(bern(data))
 print('PASS F >=',F,'and F >= 45e^3 /',J,'Bernstein leaves',leaves)
run(Q('.01'),Q('.01'),Q('.00001915'),Q(804))
run(Q('.01')-Q('.023')*Q('.55074263')**4,Q('.01')-Q('.023')*Q('.55074261')**4,Q('.00001808'),Q(811))
