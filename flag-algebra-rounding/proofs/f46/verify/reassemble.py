"""Independent assembly of the final inequalities using Fraction per host.
Input consists of the checked finite counts and Gram sums from literal permutations.
Evaluate at three values of d first. No common-denominator routines."""
from fractions import Fraction as F
import numpy as np
L=F(720*40320,28**6-28)
a,b=F(3908,10000),F(4735,10000)
delta=F(3,25000)
gamma=F(9,500)
def byhost(A):
    ev,T,M,extra=A
    nonedge=M-T
    assert nonedge.min()>=0 and T.min()>=0
    rows=[]
    for miss,yes in zip(nonedge,T):
        data=tuple((int(k),int(m[k]),colour)
             for colour,m in enumerate((miss,yes)) for k in np.flatnonzero(m))
        assert sum(v for k,v,c in data)==28
        rows.append(data)
    return rows
def table(values,d):
    # One six-graph, one complementary edge bit, and a multiplier.
    return {(k,bit):u*(bit-d)/28 for k,u in enumerate(values)for bit in (0,1)}
def independent(r,t):
    return sum(v*t[k,c]for k,v,c in r)
def tail(rows,sg,end,nums,grams):
    t=table([sg*F(q,2**34)for q in nums.tolist()],end)
    largest=max(F(g,40320*2**68)+independent(row,t)+F(sum(v for k,v,c in row if k==58),28)
          for row,g in zip(rows,grams))
    assert largest<L
    return largest
def main(rows,A,m,h,points,p8,p9):
    ev,T,M,(cycles,bad,deck,wrong)=A
    assert L==F(38400,637421)
    root=[F(v,2**50)for v in m[0].tolist()]
    role=[sum(v*(int(x[j])-L*int(x[j+6]))for j,v in enumerate(root))/168 for x in ev.raw]
    z=[gamma*(F(15,14)*int(n)-delta*int(c))/8 for n,c in zip(bad,cycles)]
    h0,h1=h.tolist()
    values=[]
    for k in range(3):
        s=F(k,2)
        d=a*(1-s)+b*s
        alpha=[((1-s)*x+s*y)/2**50 for x,y in zip(h0,h1)]
        t=table(alpha,d)
        den=40320*2**100*(4 if k==1 else 1)
        values.append([r+e+F(g,den)+independent(row,t) for r,e,g,row in zip(role,z,points[k],rows)])
    # Recover the middle coefficient by interpolation of the entire expression.
    bern=[values[0],[2*x-(u+v)/2 for u,x,v in zip(*values)],values[2]]
    for k,price in enumerate(bern):
        assert price==p8[k] and max(price)<0
        extended=[sum(price[i]for i in row)/9+gamma*F(w,36) for row,w in zip(deck.tolist(),wrong)]
        assert extended==p9[k] and max(extended)<0
    print('Fraction reconstruction by interpolation agrees on all 37188 final coefficients.')
