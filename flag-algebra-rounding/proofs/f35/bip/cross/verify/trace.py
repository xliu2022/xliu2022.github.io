"""Evaluate the nonnegative fifth-degree codegree diagnostic exactly."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
def run(d):
    A=[list(map(int,line.split()))for line in open(Path(d)/'b')]
    assert len(A)==5624 and all(len(r)==29 for r in A)
    q=420872150221
    n=10**12
    penalty=F(1,40)/F('.00232')
    V=[]
    for x in A:
        c=x[0]
        M=[31-((c>>(i*5))&31)for i in range(5)]
        num=0
        # First three positions: common absent, row-only absent, other-only absent.
        for a,b in combinations(M,2):
            r=(a&b).bit_count();u=(a&~b).bit_count();v=(b&~a).bit_count()
            if r*u*v:
                h=r-1;z=u+v-2
                num+=r*u*v*(h*(h-1)*(n-2*q)**2-2*h*z*(n-2*q)*q+z*(z-1)*q*q)
        V.append(penalty*F(num,1200*n*n)+F(x[-1],14400*(1<<86)))
    best=max((V[i]+V[x[1]])/2+F(15*(x[2]+A[x[1]][2]),64*14400)for i,x in enumerate(A))
    bound=(best-F('.0659237418'))*40
    print(q,best,float(best),float(bound),flush=True)
    assert best<F('.06592379095') and bound<F('.0000019661')
if __name__=='__main__':run(sys.argv[1])
