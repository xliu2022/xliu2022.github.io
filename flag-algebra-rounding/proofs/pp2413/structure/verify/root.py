"""Integer verification of a fixed support-point inequality. No solver."""
import sys,numpy as np
from itertools import permutations,combinations
from functools import lru_cache
from math import factorial,comb
from fractions import Fraction
if not __debug__:raise RuntimeError('keep assertions on')
T=1<<38; E=10**9; lo=104739955;hi=104769000
target=(1,3,0,2)
ranks={v:i for k in range(1,8)for i,v in enumerate(permutations(range(k)))}
@lru_cache(None)
def std(t):return tuple(sorted(t).index(i)for i in t)
def fac(z,k,h):
    if k not in z:return None
    a=z[k].tolist()
    assert len(a)==h
    return [[sum(x*y for x,y in zip(u,v))for u in a]for v in a]
def rotation(p):return tuple(p.index(len(p)-1-i)for i in range(len(p)))
def orbit(w,f):
    q=w;a=0
    for i in range(4):
        a+=f[q];q=rotation(q)
    assert q==w
    return a
@lru_cache(None)
def layout(m,k):
    by={}
    for pos in combinations(range(m),k):
        for p in permutations(range(m)):
            b=std(tuple(p[i]for i in pos))
            d=by.setdefault(b,{})
            d[pos,p]=len(d)
    return {a:i for d in by.values()for a,i in d.items()}
def splits(n,k,root):
    m=(n+k)//2
    lev=[]
    pool=tuple(i for i in range(n)if i!=root)
    def flag(r,a):
        t=tuple(sorted(r+a))
        return t,tuple(t.index(j) for j in r)
    for new in combinations(pool,k-int(root is not None)):
        r=new if root is None else tuple(sorted(new+(root,)))
        free=[i for i in pool if i not in new]
        for a in combinations(free[1:],m-k):
            b=tuple(i for i in free if i not in a)
            lev.append((r,flag(r,a),flag(r,b)))
    assert 420%len(lev)==0
    return lev,420//len(lev),layout(m,k)
def sub(p,n):
    return {a:std(tuple(p[i]for i in a))for k in range(1,n)for a in combinations(range(n),k)}
def stationary(i,yes):
    a=E*int(yes)
    return a-lo,hi-a
def global_part(file,L):
    w=file['global'].tolist()
    assert min(w)>=0 and len(w)==194
    P=tuple(permutations(range(7)))
    G=[fac(file,'G%d'%i,m)for i,m in enumerate([96]+[200]*6+[36]*120)]
    terms=[(off,*splits(7,k,None)) for k,off in [(1,0),(3,1),(5,7)]]
    out={}
    for p in P:
        t=sub(p,7)
        h=sum(1 for v in t.values()if v==target)
        u=12*((h*E-35*lo)*w[192]+(35*hi-h*E)*w[193])
        u-=20*E*sum(L[ranks[v]]for v in t.values()if len(v)==5)
        v=0
        for off,lev,c,dic in terms:
            for r,(a,b),(s,g) in lev:
                Q=G[off+ranks[t[r]]]
                if Q is None:continue
                i=dic[b,t[a]];j=dic[g,t[s]]
                v+=c*Q[i][j]
        # Include stationarity even if the Gram matrix vanishes.
        for r,(a,b),(s,g) in terms[0][1]:
            for x,y in [(terms[0][3][b,t[a]],t[s]),(terms[0][3][g,t[s]],t[a])]:
                h1,h2=stationary(x,y==target)
                u+=3*(h1*w[x]+h2*w[x+96])
        out[p]=u*T+v*E
    return max(orbit(p,out)for p in P)
def rooted(file,L,goal,band):
    w=file['roles'].tolist();lim=file['bounds'].tolist()
    assert len(w)==10 and all(len(z)==36 and min(z)>=0 for z in w)
    assert all(len(z)==600 and min(z)>=0 for z in lim)
    branch='bad'in file
    if branch:
        assert goal=='lower' and band in (440000000,-440000000)
        bad=file['bad'].tolist();cut=file['cut'].tolist()
        assert len(bad)==96 and len(cut)==600 and min(bad+cut)>=0
    G={(k,b):fac(file,'R%d_%d'%(k-1,b),m)for k,m in [(2,72),(4,25)] for b in range(k*factorial(k))}
    out={};P=tuple(permutations(range(6)))
    raw=tuple(range(6))
    regional=None
    if 'products' in file:
        from local_terms import eval_local
        regional=eval_local(file,goal)
    for p in P:
        t=sub(p,6)
        for i in raw:
            rest=tuple(j for j in raw if j!=i)
            u=420*E*L[ranks[t[rest]]];v=0
            for j in rest:
                sel=raw[:j]+raw[j+1:]
                typ=sel.index(i)*120+ranks[t[sel]]
                if goal=='tied':
                    u-=84*E*int(file['Qlinks'][typ])
                x=int(j<i)*E;y=int(p[j]<p[i])*E
                val={'tied':[],'center':[x-band],'corner':[band-x,band-y],'wedge':[band-x,x-y],
                     'diag0':[band+y-x,band+x-y],'diag':[band+y-x,band+x-y,E//2-y,E//2-x],
                     'lower':[28*E//100-x,x-18*E//100,y-x,72*E//100-y],
                     'upper':[28*E//100-x,x-18*E//100,y-72*E//100,y+x-E],
                     'dmin':[band-x-y]}[goal]
                assert len(val)==len(lim)
                if branch:u+=84*cut[typ]*(band-y if band>0 else y+band)
                u+=84*sum(a*b[typ]for a,b in zip(val,lim))
            for j,k in permutations(rest,2):
                three=tuple(a for a in rest if a!=j and a!=k)
                pos=(i,j,k)
                b=6*ranks[std(pos)]+ranks[std(tuple(p[a] for a in pos))]
                def hit(a,c):
                    yy=[p[h] for h in three]
                    yy.insert(sum(h<pos[a] for h in three),p[pos[c]])
                    return int(std(tuple(yy))==target)*E
                x=hit(0,0);y=hit(1,1)
                q=(x-lo,hi-x,y-lo,hi-y,*(hi-hit(a,c)for a,c in permutations(range(3),2)))
                u+=21*sum(w[r][b]*val for r,val in enumerate(q))
            if branch:
                for j,k in combinations(rest,2):
                    a=tuple(h for h in raw if h not in (j,k))
                    typ=24*a.index(i)+ranks[t[a]]
                    F=int(i<j and p[j]<p[i]<p[k])
                    C=int(j<i<k and min(p[j],p[k])>p[i])
                    u+=21*bad[typ]*(34600000+E*(C-F))
            elif goal in ('lower','upper'):
                A=sum(i<j and p[j]<p[i]<p[k] for j,k in combinations(rest,2))
                C=sum(j<i<k and min(p[j],p[k])>p[i] for j,k in combinations(rest,2))
                u+=21*E*T*(A if goal=='upper'else C-A)
            for k in (2,4):
                ls,c,dic=cache(i,k)
                for r,(a,b),(s,g) in ls:
                    Q=G[k,factorial(k)*r.index(i)+ranks[t[r]]]
                    if Q is not None:v+=c*Q[dic[b,t[a]]][dic[g,t[s]]]
            out[p,i]=u*T+v*E+(regional(p,i,t,rest) if regional else 0)
    if goal!='center':return 4*max(out.values())
    def combine(p,i):
        a=0
        for _ in range(4):
            a+=out[p,i];i=5-p[i];p=rotation(p)
        return a
    return max(combine(p,i)for p,i in out)
cache=lru_cache(None)(lambda i,k:splits(6,k,i))
def test(path,goal,band):
    f=np.load(path,allow_pickle=False)
    assert all(f[k].dtype==np.int64 for k in f.files)
    L=f['link'].tolist()
    assert len(L)==120 and all(L[ranks[p]]==L[ranks[rotation(p)]]for p in permutations(range(5)))
    s=Fraction(band)*E
    assert s.denominator==1
    g=global_part(f,L)
    r=rooted(f,L,goal,int(s))
    denom=1680*E*T*T
    print(path,goal,band,'global',g,'root',r,'sum',g+r,'denominator',denom)
    if goal in ('lower','upper') and 'bad' not in f:
        val=Fraction(g+r,denom)
        print('affine upper',val,float(val))
        assert val<(-Fraction(band) if goal=='lower' else Fraction(band))
        print('PASS 5040 plain, 4320 pointed hosts')
        return
    assert g+r<0
    print('PASS 5040 plain, 4320 pointed hosts. Margin >',-(g+r)*10**8//denom,'/ 10^8')
if __name__=='__main__':test(*sys.argv[1:])
