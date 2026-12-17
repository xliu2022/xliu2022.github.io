from fractions import Fraction as F
import sys
from itertools import combinations,permutations
import numpy as np
L=F('.198836597027729')
U=F('.198836959771')
four=['3142','3241','4132','4213']
coefs={'s3':{k:57 for k in four}}
def verify(s,label):
    file='results/'+s+'.npz'
    t=coefs[s]
    if label=='a':
        import lib.affine as a
        const,slope,den,P,B=a.test(file,None)
        weight=np.zeros(5040,dtype=int)
        for k,c in t.items():
            goal=int(a.rank(np.array(list(map(int,k)))))
            weight+=c*sum((v==goal).astype(int) for v in B.values())
    else:
        import lib.check_flags as b
        lines,den=b.verify(file,band='rows')
        const,slope=map(np.array,zip(*lines))
        def count(p):
            r=0
            for z in combinations(p,4):
                v=''.join(str(i+1)for i in b.code(z))
                r+=t.get(v,0)
            return r
        weight=np.array([count(p)for p in permutations(range(7))])
    assert len(weight)==5040
    print('Linear inequality at a maximizer',s,label,t)
    for x in [L,U]:
        val=max((a*x.denominator-b*x.numerator)*35000+den*x.denominator*int(c)for a,b,c in zip(const,slope,weight))
        excess=F(val,35000*den*x.denominator)
        print('endpoint',x,'upper excess',excess,float(excess),'p4 sum',float(1000*excess/min(t[k]for k in four)),flush=True)
        if s in ceilings:assert excess < F(ceilings[s])
    print('PASS',s,label)
ceilings={'s3':'.00000121151'}
if __name__=='__main__':verify(*sys.argv[1:])
