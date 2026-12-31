"""Coefficientwise proof on two simplices. Standard library, all integers.
Decompose every linear factor into constant part plus D times error proportions.
No sampling or numerical interpolation.
"""
from fractions import Fraction as R
from itertools import combinations, permutations, product, combinations_with_replacement as cw
from math import prod
if not __debug__:raise ValueError("enable assertions")
K=100000
def edge(a,b):return int((a+1)%5==b)+2*int((b+1)%5==a)
errs=[(j,s)for j in range(1,5)for s in range(3)if s!=edge(0,j)]
assert len(errs)==8
def terms(mode,y):
    # s is a vector of five weight vertices, r a vector of eight error letters
    if mode==0:lo,hi=19500,22000
    else:lo,hi=19700,20075
    def const(a):return (a,[0]*8)
    w=[const([lo+(hi-lo)*int((i==j) if not mode else (i!=j))for i in range(5)])for j in range(5)]
    assert all(sum(t[0][i]for t in w)==K for i in range(5))
    def add(a,b):return tuple([r+s for r,s in zip(u,v)]for u,v in zip(a,b))
    def f(j,s):
        if j==0:return w[0] if s==y else const([0]*5)
        correct=edge(0,j)==s
        v=[int(k==j)*(int(g==s)-int(correct))for k,g in errs]
        return (w[j][0]if correct else [0]*5,v)
    # distinct colours
    for X in combinations(range(1,6),3):
        col=[x-1 for x in X]
        for p in permutations(range(4)):
            def path(i,j):return int(p[i]+1==p[j])+2*int(p[j]+1==p[i])
            if all(path(i+1,j+1)==edge(col[i],col[j])for i,j in combinations(range(3),2)):
                yield 4,tuple(f(x,path(0,i+1))for i,x in enumerate(col))
    for a,b,c in combinations(w[1:],3):yield -4,(a,b,c)
    # repeated colours and upper bounds for the within-class contribution
    for i in range(5):
        n,u,v=[f(i,j)for j in range(3)]
        for j in range(5):
            if j==i or edge(i,j):continue
            yield 4,(n,u if i else w[0],f(j,2))
            yield 4,(n,v if i else w[0],f(j,1))
        if i==0:continue
        yield 4,(n,u,v)
        yield 1,(n,n,v if i in (1,2) else u)
        if i in (2,3):
            j=6-i if i==2 else 1
            # when i=2 use j=4, when i=3 use j=1
            delta=const([hi-lo]*5)
            for s in range(3):
                if s!=edge(0,j):delta=add(delta,f(j,s))
            yield 1,(delta,delta,u if i==2 else v)
def run(mode,y):
    # Store exact coefficients of J/D in three arrays
    # L[i,j,a] w_i w_j e_a + Q[i,a,b] w_i D e_a e_b + C[a,b,c] D^2 e_a e_b e_c.
    L=[[[0]*8 for _ in range(5)]for _ in range(5)]
    Q=[[[0]*8 for _ in range(8)]for _ in range(5)]
    C=[[[0]*8 for _ in range(8)]for _ in range(8)]
    constant=[[[0]*5 for _ in range(5)]for _ in range(5)]
    for k,t in terms(mode,y):
        for choices in product((0,1),repeat=3):
            a,b,c=[t[h][choices[h]]for h in sorted(range(3),key=choices.__getitem__)]
            B=(constant,L,Q,C)[sum(choices)]
            for i,x in enumerate(a):
                for j,z in enumerate(b):
                    for l,o in enumerate(c):B[i][j][l]+=k*x*z*o
    for xyz in cw(range(5),3):
        assert not sum(constant[i][j][k]for i,j,k in permutations(xyz))
    tests=0
    bounds=[(0,5500,0,6200)] if mode==0 else [(0,2550,2,910),(2550,3600,0,-4100),(3600,4500,0,-3300),(4500,5500,0,-2300)]
    for d,e,alpha,cut in bounds:
        best=None
        for (i,D),(j,E) in cw(product(range(5),(d,e)),2):
            for z in cw(range(8),3):
                num=sum(L[i][j][a]+L[j][i][a]+Q[i][a][b]*E+Q[j][a][b]*D+2*C[a][b][c]*D*E for a,b,c in permutations(z))
                # Symmetrise 2 x 6 assignments. Multiply J/D by 6/4 to return to probabilities
                num+=4*K*alpha*(D+E)
                assert num<=8*K*cut,(mode,y,z,num,cut)
                if best is None or num>best:best=num
                tests+=1
        print('box',mode,'role',y,'D',d,e,'max',R(best,8*K*K),'cut',R(cut,K))
    return tests
if __name__=='__main__':print('PASS near, coefficients',sum(run(m,y)for m in range(2)for y in range(3)))
