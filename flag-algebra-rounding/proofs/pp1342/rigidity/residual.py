"""Independent enumeration of the charge for each left cutoff and external count.
An integer width denotes an increasing uniform block. Densities are unnormalised
and multiplied by 24 when four points are counted.
"""
from itertools import combinations, combinations_with_replacement, permutations
from fractions import Fraction as Q
from functools import lru_cache

@lru_cache(None)
def subsets(n):
    for4=[]
    for a,b,c,d in combinations_with_replacement(range(n),4):
        if c>=d:continue
        # Only the two middle points may be repeated in a 1342 copy.
        if a==b:continue
        for4.append((a,b,c,d,12 if b==c else 24))
    return for4

def copies(order,wt,mask=None):
    result=0
    for i,j,k,s,w in subsets(len(order)):
        a,b,c,d=order[i],order[j],order[k],order[s]
        if a<d<b<=c and (mask is None or max(a,b,c,d)>mask):
            result+=w*wt[a]*wt[b]*wt[c]*wt[d]
    return result

def charge():
    cnt=0
    for a in permutations(range(6)):
        wt=[2,3,1,2,1,3]
        v=sum(wt)
        for bound in [2,3,4]:
            y=sum(wt[:bound+1])
            assert 2*y>=v
            X=sum(wt[x]*wt[z] for x,z in combinations(a,2) if x>bound>=z)
            W=sum(wt[x]*wt[z] for x,z in combinations(a,2) if x>z>bound)
            n=copies(a,wt,bound)
            assert 2*n<=3*(v+y)**2*X+24*y*(v-y)*W
            cnt+=1
    print("PASS cutoff charge:",cnt)

def residual():
    count=0
    for a in permutations(range(6)):
        for size in [2,3,4]:
            L=a[:size]; T=tuple(sorted(a[size:],reverse=True))
            order=L+(7,9,8,6)+T
            wt=[1+a[i%6]%4 for i in range(10)]
            v=sum(wt[i] for i in L)
            H,d,b,j=wt[7],wt[9],wt[8],wt[6]
            C=Q((v+H)*d*d,2)
            Cp=Q((d+H)**2+2*b*H+b*b,2)
            Y=sum(wt[i]*wt[k] for i in L for k in T if i<k)
            I=sum(wt[i]*wt[p]*wt[k] for i,p in combinations(L,2) for k in T if i<k<p)
            ext=b*Q(C)+j*v*Cp+(Cp+Q(j*j,2))*Y+(H+d+b+j)*I
            assert copies(order,wt)-copies(L+T,wt)==24*ext
            count+=1
    print('PASS external count:',count)

if __name__=='__main__':
    charge()
    residual()
