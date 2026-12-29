from coeff import *
from extend import checkE
def family(enriched=True):
 z=coeff()
 if enriched:
  for x in 'abcd':z[x+'eeeee',0,0]+=Q(1,384)
 return z
def params(enriched):
 u=([245752693193964558698730951179,305329998821230738239468275932,187654007570781085920453219855,550742619792644655308429171315] if enriched else [245747096397621284000996990882,305444316673302506361502735206,187675574933579055698927246010,550472540620111339521486281741])
 a,b,c,p=[Q(i,10**30)for i in u]
 w=[a,b,c,c,1-a-b-2*c];return w,p
def evaluate(enriched):
 w,p=params(enriched)
 a,b,c,d,e=w
 assert min(w)>0 and 0<p<1 and sum(w)==1
 X=[a,(c+d)/(1-a),b/(b+e),p]
 val=0;grad=[0]*4
 for(t,i,j),r in family(enriched).items():
  v=360*math.prod(w[parts.index(c)]for c in t)*p**i*(1-p)**j*r
  val+=v
  A,B,C,D,E=map(t.count,parts)
  for k,(m,n) in enumerate([(A,6-A),(C+D,B+E),(B,E),(i,j)]):
   grad[k]+=v*(m/X[k]-n/(1-X[k]))
 U=val+50*sum(v*v for v in grad)
 scale=10**40
 print('lower',val*scale//1,'upper',U*scale//1+1,'times 10^-40')
 assert val*scale//1==U*scale//1
 assert val > Q('0.07596419268663613921447789' if enriched else '0.07596232536140507172901876')
 return X
if __name__=='__main__':checkE();evaluate(True);evaluate(False)
