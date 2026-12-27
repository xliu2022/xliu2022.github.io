"""Verify a seven-vertex defect table by integer arithmetic. Standard library only."""
from itertools import combinations, permutations, product
from pathlib import Path
import sys,json
S=10**8
B=294*S//1000
V=tuple(range(1,8))
pairs=tuple(combinations(V,2))
lines={frozenset((i,j,i^j))for i,j in pairs}
pencils={i:tuple(t for t in lines if i in t) for i in V}
def check(b,*args):
    if not b: raise ArithmeticError("Verification failed",*args)
def edge(i,j):return (1 << (7*i+j)) + (1 << (7*j+i))
def star(x,i):return (x >> (7*i)) & 254
def encode(edges):return sum(edge(*t) for t in edges)
def independent(x,y):return all(not (star(x,i) & y) for i in V if y & (1<<i))
def family():
    fam=set()
    for t in product(*(pencils[i] for i in V)):
        v=[0]
        for i,j in pairs:
            if i not in t[j-1] and j not in t[i-1]:
                a=edge(i,j)
                v += [x+a for x in v]
        fam.update(v)
    good={encode((i,j)for i,j in pairs if k not in (i,j,i^j))for k in V}
    check(len(fam)==105368 and {x for x in fam if x.bit_count()>=24}==good)
    return fam,good
def clique(c):
    n=len(c);a=4*S+sum(c)
    if n*max(c)<a:check(16*n*S*S+n*sum(x*x for x in c)<=a*a,c)
def read(path,fam,good):
    group=[(0,)+p for p in permutations(V) if all((p[i-1]^p[j-1])==p[(i^j)-1]for i,j in pairs)]
    check(len(group)==168)
    rows=json.loads(Path(path).read_text('utf8'))
    table={}
    for row in rows:
        check(len(row)==16 and all(type(i)is int and i>=0 for i in row))
        x,h,*r=row
        check(x in fam and x not in table and x not in good)
        c,r=r[:7],r[7:]
        check(all(a>=b for a,b in zip(c,r)))
        D=12-x.bit_count()//2
        L=S*(1+4*D)-sum(c)
        check(10*h>=7*S and (D==1 or 100*h>=117*S) and (D!=2 or h<=2*S),D,h)
        check(20*L>=min(9*h,13*S),x,h,L)
        support=[(i,j) for i,j in pairs if x&edge(i,j)]
        for p in group:
            y=encode((p[i],p[j]) for i,j in support)
            w=[None]*8
            for i in V:w[p[i]]=(h,c[i-1],r[i-1])
            check(table.setdefault(y,w)==w)
    check(len(rows)==744 and table.keys()==fam-good)
    return rows,table
def verify(path):
    fam,good=family()
    rows,table=read(path,fam,good)
    n=m=g=0
    for x,*_ in rows:
        D=12-x.bit_count()//2
        for i in V:
            u=star(x,i)
            z=x-encode((i,j)for j in V if u&(1<<j))
            h,c,r=table[x][i]
            opt=[]
            for v in range(0,256,2):
                if v & (1<<i):continue
                y=z+encode((i,j)for j in V if v&(1<<j))
                if y not in fam:continue
                A=int(independent(z,u&v))
                if y in good:
                    d=(D-A)*S
                    check(d>=S)
                    check((c-S*(D+3*A))*(d-B)>=(h-d)**2,x,i,y)
                    g+=1
                else:
                    E=12-y.bit_count()//2
                    hh,cc,rr=table[y][i]
                    X=c+2*h-2*S*(D-E+A)
                    Y=cc+2*hh-2*S*(E-D+A)
                    Z=r+rr+2*(h+hh)-4*S*A
                    check(min(X,Y)>=0 and (Z<=0 or 4*X*Y>=Z*Z),x,i,y,X,Y,Z)
                    n+=1
                    if A:opt.append((v,rr))
            for j,(v,a) in enumerate(opt):
                clique((r,a));m+=1
                for w,b in opt[j:]:
                    if u&v&w or not independent(z,v&w):continue
                    clique((r,a,b));m+=1
    check(m==1280828)
    print("Verified. Orbits, bad-bad transitions, good-bad transitions, clique tests:",len(rows),n,g,m)
if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('trans_top.json'))
