"""Pair inequalities for the weighted Fano-frame argument. Standard library only."""
from pathlib import Path
from itertools import permutations,combinations
from math import isqrt
from fractions import Fraction as F
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trans_check import S,B,V,pairs,check,read,family,star,independent,encode
K=36
T=F(9,10)
R=F(3,175)
A=10**7
sub={m:sorted([n for n in range(0,256,2) if (n&m)==n],key=int.bit_count,reverse=True)for m in range(0,256,2)}
group=[(0,)+p for p in permutations(V) if all((p[i-1]^p[j-1])==p[(i^j)-1]for i,j in pairs)]
P={i:encode((j,k) for j,k in pairs if i not in (j,k,j^k))for i in V}
ok={i:[independent(P[i],m)for m in range(256)]for i in V}

def sqrtlo(x):
    check(x>=0)
    return F(isqrt(int(A*A*x)),A)
def lo(u,l):
    q=max(0,sqrtlo(u)+F(1,A)-sqrtlo(K*l))
    v=u-q*q/(1-K*R)
    check(v>0)
    return int(A*v)
def triangles(x):
    return [sum(1<<j for j in t)for t in combinations(V,3) if all(star(x,i)>>j&1 for i,j in combinations(t,2))]
def tri_free(m,tr):
    return all((m&n)!=n for n in tr)
def datum(x,table):
    c=[2*S*star(x,i).bit_count()+table[x][i][1]for i in V]
    t=sum(c)
    tr=triangles(x)
    return [7*y-t for y in c],tr,[star(x,i)for i in V]
def dot(c,d):return sum(x*y for x,y in zip(c,d))
def test(path):
    rows,table=read(path,*family())
    rec=[]
    for x,*_ in rows:
        c,tr,nb=datum(x,table)
        m=next(y.bit_count() for y in sub[254] if tri_free(y,tr))
        h=F(table[x][1][0],S)
        l=F(49*S-sum(2*S*star(x,i).bit_count()+table[x][i][1]for i in V),S)
        u=7*h*h*S/B
        lower=lo(u,l) if l<K*R*R*u else int(A*l/R)
        v=min(lower,lo(7*(2*T*h-T*T)*S/B,l))
        rec.append((x,c,tr,nb,m,v,sorted(c)))
    scale=(7*S)**2
    todo={};full=0;n=0;best=None
    for i,(x,c,tx,sx,m,v,sc) in enumerate(rec):
        for y,d,ty,sy,r,w,sd in rec[i:]:
            n+=1
            coarse=(v+w)*scale-A*(dot(sc,sd)+(14*min(m,r)-49)*scale)
            if coarse>=0:continue
            if y not in todo:
                ys={encode((p[a],p[b])for a,b in pairs if star(y,a)>>b&1)for p in group}
                todo[y]=[datum(z,table)for z in ys]
            for dy,tri,nb in todo[y]:
                full+=1
                pa=sum(1<<j for j in V if ok[j][sx[j-1]&nb[j-1]])
                alpha=next(a.bit_count() for a in sub[pa] if tri_free(a,tx)and tri_free(a,tri))
                margin=(v+w)*scale-A*(dot(c,dy)+(14*alpha-49)*scale)
                check(margin>=0,x,y,margin)
                best=margin if best is None or margin<best else best
    check(n==744*745//2)
    print("Pair certificate verified. Orbit pairs:",n,"Explicit labelled comparisons:",full)
    print("Minimum margin among explicit comparisons:",F(best,A*scale) if best is not None else "none")
if __name__=='__main__':test(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("trans_top.json"))
