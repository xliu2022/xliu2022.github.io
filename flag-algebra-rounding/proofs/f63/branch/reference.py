"""Rational enclosures of the template statistics used in the branch test."""
from center import t0, f, Q, probs, grid
from itertools import permutations,product
def reference():
 lo,hi=t0,t0+Q('1e-40')
 assert f(lo)*f(hi)<0
 def interval(coeffs):
    def endpoint(up):
        return sum(h*(hi if (h>=0)==up else lo)**j for j,h in enumerate(coeffs))
    return endpoint(False),endpoint(True)
 assert interval([-126,368,-450,188,70,-108,42])[0]>0
 A=interval([-26,0,26,-16]);B=interval([-91,-122,119,48,-86,2]);assert B[1]<0
 a=[x/y for x,y in product(A,B)]
 b=[x*y for x,y in product(a,(lo,hi))]
 c=[1-4*(x+y) for x,y in product(a,b)]
 h=10**28
 w=grid(h)
 for z,k in [(a,1),(b,6),(c,0)]:
    assert min(z)>0 and max(abs(t-Q(w[k],h)) for t in z)<Q(10,h)
 # Entrywise error <10/h, hence total variation <50/h per draw.
 assert min(w)>=0 and sum(w)==h
 p=360*sum(x[i]*x[j]*x[k]**2*y[i]*y[l]for x,y in [(w[:5],w[5:]),(w[5:],w[:5])] for i,j,k,l in permutations(range(5),4))
 assert Q('0.08991073600177990580')+Q(300,h)<Q(p,h**6)<Q('0.08991073600177990581')-Q(300,h)
 screen=['.4578722676004274','.3463144035686845','.1006344838271372']
 err=max(abs(x-Q(y))for x,y in zip(probs(h),screen))+Q(150,h)
 print('rational enclosure verified, max error in d,u,v <',float(err))
 assert err<Q('1e-15')
 return screen
if __name__=='__main__':reference()
