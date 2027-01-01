"""Independent verification, Python 3.10+ only. No search routines or small graph files."""
import itertools as it, json
from fractions import Fraction
from collections import Counter
from pathlib import Path
def need(ok):
    if not ok: raise ValueError('invalid certificate')
def psd(C):
    n=len(C)
    need(all(len(r)==n and all(type(x)==int for x in r)for r in C))
    need(C==[list(r)for r in zip(*C)])
    b=[r[:]for r in C]; d=1
    for i in range(n):
        p=b[i][i];need(p>0)
        for j in range(i+1,n):
            for k in range(j,n):
                q,r=divmod(b[j][k]*p-b[i][j]*b[i][k],d)
                need(r==0);b[j][k]=q
        d=p
def tables():
    d=json.loads(Path(__file__).with_name('coloured.json').read_text())
    D=d['den'];need(type(D)==int and D>0)
    need(len(d['U'])==len(d['Q'])==6)
    R={}
    for t,Q,U in zip((0,1,3,7,15,-1),d['Q'],d['U']):
        psd(Q)
        # Construct all flags from allowed bits, up to adding a single vertex.
        ids=set()
        for a,b,c,e,f in it.product(range(2),repeat=5):
            if t==-1:
                u=min(a+2*b+4*c+8*e,b+2*a+4*e+8*c)
                ids.add(u)
                if a!=b and c and e:ids.add(u+16)
                continue
            # At roots 0,1,2 set the side of 1,0,0 to zero, respectively.
            # The side of 0 in the new vertex row is zero as well.
            w=a+2*b+4*c+8*e+16*f
            ab=a and b and e
            ac=(a!=(t&1)) and c and f
            bc=(b!=((t>>1)&1)) and (c!=((t>>2)&1)) and e!=f
            for p,q,r in it.product(range(2),repeat=3):
                if p<=ab and q<=ac and r<=bc:ids.add(w+32*p+64*q+128*r)
        ids=sorted(ids)
        need(len(U)==len(Q) and all(len(row)==len(ids) and all(type(x)==int for x in row)for row in U))
        def mult(L,R):return [[sum(x*y for x,y in zip(r,s))for s in zip(*R)] for r in L]
        G=mult(list(zip(*U)),mult(Q,U))
        R[t]={(x,y):G[i][j]for i,x in enumerate(ids)for j,y in enumerate(ids)}
    print('PASS compressed positive definite ranks',list(map(len,d['Q'])))
    return D,R
V=range(5);P=list(it.permutations(V))
trip=list(it.combinations(V,3));ts=[sum(1<<j for j in e)for e in trip]
def read(w):
    B=[[0]*5 for _ in V]
    for x in V:
        for j in [i for i in V if i!=x][1:]:
            B[x][j]=w&1;w>>=1
    return B
def form(B,p):
    code=0;place=1
    for x in p:
        u=[B[x][i] for i in p if i!=x]
        for z in u[1:]:
            if z!=u[0]:code+=place
            place*=2
    return code
def classes():
    seen=set()
    for w in range(32768):
        if w in seen:continue
        B=read(w)
        orbit={form(B,p)for p in P}
        need(w in orbit and seen.isdisjoint(orbit))
        seen.update(orbit);yield w,B,len(orbit)
    need(len(seen)==32768)
def compatible(B):
    return {s for s,u in zip(ts,trip) if all(B[a][b]!=B[a][c] for a,b,c in it.permutations(u))}
def actual(A):
    for n in range(len(A)+1):
        for edges in it.combinations(A,n):
            E=set(edges)
            # F32 iff the three vertices outside a pair form an edge
            # and all three extensions of the pair are edges.
            if not any(all(((31^e)|(1<<x))in E for x in V if e>>x&1) for e in E):
                yield E
def pts(x,y,z):return (1<<x)|(1<<y)|(1<<z)
def value(B,E,R):
    total=0
    for i,j,k,l,m in P:
        def X(a,b,c):return B[a][b]^B[a][c]
        def Y(a,b,c):return int(pts(a,b,c) in E)
        t=X(i,j,k)+2*X(j,i,k)+4*X(k,i,j)+8*Y(i,j,k)
        if t in R:
            def u(z):
                return X(i,j,z)+2*X(j,i,z)+4*X(k,i,z)+8*X(z,i,j)+16*X(z,i,k)+32*Y(i,j,z)+64*Y(i,k,z)+128*Y(j,k,z)
            total+=R[t][u(l),u(m)]
        for h in (0,1):
            def f(v,w):
                def g(a,b):return (B[i][a]^h)+2*(B[i][b]^h)+4*X(a,b,i)+8*X(b,a,i)
                return min(g(v,w),g(w,v))+16*Y(i,v,w)
            total+=R[-1][f(j,k),f(l,m)]
    return total
def main():
    D,R=tables();cnt=Counter();full=Counter();sz=0;low=None;tight=[]
    for w,B,orb in classes():
        cnt['colour']+=1;A=compatible(B)
        for E in actual(A):
            cnt['rows']+=1;sz+=orb
            gap=D*(30-12*len(E))-value(B,E,R)
            need(gap>=0)
            if not gap:
                need(A==E)
                b=sum(sum(int(B[x][y]==B[y][x]) for x,y in it.combinations(t,2))%2 for t in trip)
                full[b]+=1;tight.append(w)
                if b==0:
                    T=[row[:] for row in B]
                    for x in range(1,5):
                        if T[0][x]==T[x][0]:T[x]=[1-b for b in T[x]]
                    need(all(T[i][j]!=T[j][i] for i,j in it.combinations(V,2)))
                    for i in V:T[i][i]=0
                    for t in trip:
                        if pts(*t) in E:
                            d={sum(T[i][j]for j in t) for i in V if i not in t}
                            need(not {0,3}<=d)
            else:low=gap if low==None else min(gap,low)
    print(cnt,'labelled with row flips fixed',sz,'tight by odd agreement count',full)
    need(cnt==dict(colour=360,rows=1184)and full=={0:8,3:12})
    print('PASS 1/4. Strict margin',Fraction(low,120*D),'tight codes',tight)

if __name__=='__main__':main()

