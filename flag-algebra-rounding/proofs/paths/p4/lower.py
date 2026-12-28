"""Run from a freshly extracted directory. Requires numpy and numba."""
from itertools import product, combinations
from math import prod
from fractions import Fraction as F

if not __debug__: raise RuntimeError("Keep assertions enabled")
def edge(i,j):
    if i//16==j//16:return int((i^j).bit_count() in (1,2))
    a,b=min(i,j),max(i,j)-16
    for k,y in enumerate([1,10,7,14]):
        if (a>>k)&1:b^=y
    return int(b in [0,1,5,7,8,11])
def path(w):
    return int(sorted(sum(x>0 for e,x in w.items() if i in e) for i in range(4))==[1,1,2,2])
def main():
    E=list(combinations(range(4),2))
    for word in product([-1,1],repeat=6):
        w=dict(zip(E,word))
        a=prod(word)
        s=sum((-1 if set(u)&set(v) else 1)*w[u]*w[v] for u,v in combinations(E,2))
        assert 16*path(w)==(3+s)*(1-a)
    V=range(32)
    B=[[2*edge(i,j)-1 for j in V]for i in V]
    assert all(sum(row)==0 for row in B)
    paths=sum(path({(u,v):B[x[u]][x[v]]for u,v in E})for x in combinations(V,4))
    assert paths==8800
    t4=t6=0
    for i,j,k,l in product(V,repeat=4):
        x=B[i][j]*B[j][k]*B[k][l]*B[l][i]
        t4+=x;t6+=x*B[i][k]*B[j][l]
    assert F(t4,32**4)==F(11,256) and F(t6,32**4)==-F(15,128)
    L=F(24*paths,32**4-32)
    assert L==F(6600,32767)
    print('PASS. Sign expansion, path count and signed densities.')
if __name__=='__main__':main()
