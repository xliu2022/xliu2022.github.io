"""The two-root counts and the Hessian on each block."""
import itertools as it
from math import prod
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Assertions must be enabled")
def edge(i,j):
    return (i^j)!=1
w=[1,1,2,2,2,2]
def hit(keys,flip):
    d=[0]*len(keys)
    for i,j in it.combinations(range(len(keys)),2):
        if edge(keys[i],keys[j])^(i==0 and j==1 and flip):d[i]+=1;d[j]+=1
    return sorted(d)==([2,3,3,4,4] if len(keys)==5 else [0,2,3,3,4,4])
def count(pair,r,f):
    return sum(prod(w[i] for i in u) for u in it.product(range(6),repeat=r) if hit(pair+u,f))
def main():
    B=Q(174,625);a=Q('.832');ap=Q('.833');t=Q('.167');tp=Q('.168')
    assert 5*B*(a-Q('.078'))**4>Q('.44')
    assert 30*Q('.078')*(tp*ap**2+Q('.034')*ap**3)<Q('.32')
    assert B*((ap-Q('.078'))**5+tp**5)+Q('3.5')*(Q('.0013')*ap**5+tp**4)+5*tp*Q('.04')<Q('.1120645562')
    assert Q('6.95')*tp**3<Q('.2')
    assert B*a**4>Q('.001')
    assert 4*t**3*a*Q('.096')>Q('.001')
    assert 4*a**3*t*Q('.096')>Q('.001')
    K=[[0]*6 for _ in range(6)]
    classes=set()
    for i,j in it.combinations_with_replacement(range(6),2):
        good,bad=[count((i,j),3,b) for b in (0,1)]
        assert good-bad>=96
        assert count((i,j),4,0)==count((i,j),4,1)==0
        classes.add((good,bad))
        K[i][j]=K[j][i]=good
    assert sorted(classes)==[(210,0),(240,0),(282,186),(288,144),(294,168),(312,198)]
    assert all(sum(x*y for x,y in zip(row,w))==2784 for row in K)
    basis=[[1,-1,0,0,0,0],[0,0,1,-1,0,0],[0,0,0,0,1,-1],[0,0,1,1,-1,-1],[-2,-2,1,1,1,1]]
    for p,v in enumerate(basis):
        for q,u in enumerate(basis):
            assert sum(v[i]*u[j]*K[i][j] for i,j in it.product(range(6),repeat=2))==(-96,-204,-204,-264,-360)[p]*(p==q)
    s=[Q(1,5),Q(2,5),Q(2,5)]
    for i,r in enumerate(s):
        assert (r*((1-r)**2/2-sum(t*t/4 for j,t in enumerate(s) if i!=j))-sum(t**3/4 for j,t in enumerate(s) if i!=j))/2==[Q('.008'),Q('.017'),Q('.017')][i]
    print('21 unordered pairs',sorted(classes),'Hessian test positive for -K on the tangent space')
if __name__=='__main__':main()
