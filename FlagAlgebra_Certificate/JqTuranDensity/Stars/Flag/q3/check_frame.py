"""Verify the uncolored inequalities and the weighted frame inequality for J5.
All arithmetic for the proof is integer or rational, including PSD checks.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json

def require(condition):
    if not condition:
        raise ValueError("Certificate rejected")

def check_types(x):
    if isinstance(x,dict):
        for v in x.values():
            check_types(v)
    elif isinstance(x,list):
        for v in x:
            check_types(v)
    else:
        require(type(x) in (str,int))

def square(data,n):
    """Unpack the upper triangle by columns and prove PSD by exact elimination."""
    require(len(data)==n*(n+1)//2 and all(type(t)==int for t in data))
    A=[[0]*n for _ in range(n)]
    for j in range(n):
        for i in range(j+1):
            A[i][j]=A[j][i]=data[j*(j+1)//2+i]
    U=[row[:] for row in A]
    previous=1
    for j in range(n):
        pivot=U[j][j]
        require(pivot>=0)
        if not pivot:
            require(not any(U[j][j:]))
            continue
        for i in range(j+1,n):
            for k in range(i,n):
                q,r=divmod(pivot*U[i][k]-U[j][i]*U[j][k],previous)
                require(r==0)
                U[i][k]=q
        previous=pivot
    return A

def pairs(n):
    return [(i,j) for j in range(n) for i in range(j)]

def pos(i,j):
    i,j=sorted((i,j))
    return j*(j-1)//2+i

def bit(t,j):
    return (t>>j)&1

def adj(t,i,j):
    return bit(t,pos(i,j))

def allbits(n):
    return (1<<n)-1

def full(n):
    return allbits(comb(n,2))

def rename(m,p):
    return sum(bit(m,h)<<pos(p[i],p[j]) for h,(i,j) in enumerate(pairs(len(p))))

canonical={}
def pattern(n,m):
    if (n,m) not in canonical:
        orbit=set(rename(m,p) for p in permutations(range(n)))
        rep=min(orbit)
        for t in orbit:
            canonical[n,t]=rep
    return canonical[n,m]

@lru_cache(None)
def independent_number(n,m):
    for k in range(n,-1,-1):
        if any(all(not adj(m,i,j) for i,j in combinations(S,2))
               for S in combinations(range(n),k)):
            return k

def choices(bits):
    t=bits
    while True:
        yield t
        if t==0:
            break
        t=(t-1)&bits

@lru_cache(None)
def core(n,m):
    L=[i for i in range(n) if any(adj(m,i,j) for j in range(n) if i!=j)]
    t=sum(adj(m,L[i],L[j])<<h for h,(i,j) in enumerate(pairs(len(L))))
    return len(L),pattern(len(L),t)

def add_link(r,n,m,x):
    require(0<=r<=rank and 0<=m<=full(n))
    if r+independent_number(n,m)>rank:
        return
    # The r clique vertices and all isolated vertices of the nonedge
    # pattern are exchangeable. Remove them and remember the total size.
    b,t=core(n,m)
    ordinary[r+n,b,t]+=x

def flag_product(a,root,f,g):
    # The nonedge pattern on a fixed vertices is root. The two sets of
    # extensions are on disjoint labels. Edges between them are unspecified.
    n=a
    mask=full(a)
    m=root
    for b,z in (f[:2],g[:2]):
        require(b>=0 and 0<=z<1<<(comb(a+b,2)-comb(a,2)))
        labels=list(range(a))+list(range(n,n+b))
        for t,(i,j) in enumerate(pairs(a+b)[comb(a,2):]):
            h=pos(labels[i],labels[j])
            m|=bit(z,t)<<h
            mask|=1<<h
        n+=b
    return n,mask,m

def link_terms(c):
    for r,a,u,op,flags,data in c["link"]:
        require(a>=0 and all(len(f)==2 for f in flags))
        require(0<=r<=rank and 0<=u<=full(a) and op in ("no","mass"))
        A=square(data,len(flags))
        for i,f in enumerate(flags):
            for j,g in enumerate(flags):
                x=-A[i][j]
                if not x:
                    continue
                n,mask,m=flag_product(a,u,f,g)
                for h in choices(full(n)^mask):
                    add_link(r,n,m|h,x)
                if op=="mass":
                    for h in choices(full(n+1)^mask):
                        add_link(r,n+1,m|h,-x)
    for n,m,x in c["link_extend"]:
        add_link(0,n,m,x)
        for h in choices(full(n+1)^full(n)):
            add_link(0,n+1,m|h,-x)
    # Transfer the 5-point link marginal to the 6-point triple system.
    bridge=[0]*1024
    for m,x in c["link_to_six"]:
        require(0<=m<1024)
        for t in set(rename(m,p) for p in permutations(range(5))):
            add_link(0,5,t,-x)
            bridge[t]+=x
    return bridge

triples=sorted(combinations(range(6),3),key=lambda a:a[::-1])
def triple(i,j,k):
    return triples.index(tuple(sorted((i,j,k))))

def four_groups(k):
    # Permutations preserving the first k occupied triples among the four.
    root=(1<<k)-1
    group=[p for p in permutations(range(4))
           if sum(1<<triple(p[i],p[j],p[l]) for i,j,l in triples[:k])==root]
    canonical=[min(rename(t,p) for p in group) for t in range(64)]
    seen=sorted(set(canonical))
    return [seen.index(t) for t in canonical]

def clique_cuts(c):
    # A row specifies cliques C in link 0 and (optionally) B in link i.
    # The selector is zero off the common neighborhood. Check the cliques
    # directly, so no list of pre-certified types is needed.
    T={}
    for root,code,vec,x in c["cuts"]:
        require(x>=0 and 0<=root<16)
        i=0
        B=[]
        if code=="all":
            C=[]
        elif code[0]=="n":
            C=[code[1]]
        elif code[0]=="d":
            i=code[1]
            C=[i]
            B=[0]
        elif code[0] in ("n2","d2","d3"):
            C=[code[1],code[2]]
            if code[0]!="n2":
                i=code[1]
                B=[0] if code[0]=="d2" else [0,code[2]]
        elif code[0] in ("n3","d4","d5","d6"):
            C=[1,2,3]
            if code[0]!="n3":
                i=1
                B=[0,2,3][:int(code[0][1])-3]
        else:
            raise ValueError("Unknown cut")
        require(0<=i<4 and (not B or i!=0))
        mask=0
        for r,U in ((0,C),(i,B)):
            require(len(set(U))==len(U) and set(U)<=set(range(4))-{r})
            for j in U:
                mask|=1<<(triple(r,j,4)-4)
            for j,k in combinations(U,2):
                require(bit(root,triple(r,j,k))==1)
        ids=[v for v in range(64) if (v&mask)==mask]
        require(len(ids)==len(vec) and all(type(t)==int and t>=0 for t in vec))
        a,b=rank-len(C),rank-len(B)
        W=T.setdefault((root,i,a,b),[0]*4096)
        for j,u in zip(ids,vec):
            for k,v in zip(ids,vec):
                W[j+64*k]+=x*u*v
    return T

points=[(1,i,j) for i in range(3) for j in range(3)]+[(0,1,j) for j in range(3)]+[(0,0,1)]
base=[12,9,0,4]
def pg_edge(i,j,k):
    a,b,c=points[i]
    d,e,f=points[j]
    u,v,w=points[k]
    return int(bool((a*e*w+b*f*u+c*d*v-c*e*u-a*f*v-b*d*w)%3))

def code(B,x):
    return sum(pg_edge(B[i],B[j],x)<<pos(i,j) for i,j in pairs(4))

def check_geometry():
    count=0
    seen=set()
    for B in combinations(range(13),4):
        if not all(pg_edge(*t) for t in combinations(B,3)):
            continue
        count+=1
        ids=[code(B,x) for x in range(13)]
        require(len(set(ids))==13)
        diag=tuple(x for x,v in enumerate(ids) if bin(v).count('1')==4)
        require(len(diag)==3 and pg_edge(*diag) and diag not in seen)
        seen.add(diag)
        for x,v in enumerate(ids):
            num=sum(all(pg_edge(*t) for t in combinations(B[:i]+(x,)+B[i+1:],3))
                    for i in range(4))
            require(num=={3:1,4:0,5:2}[bin(v).count('1')])
    require(count==234 and len(seen)==234)
    print("Projective geometry check passed")

def frame_table(s):
    col={code(base,x):x for x in range(13)}
    T={}
    def swaps(A,x):
        return [j for j in range(4) if all(pg_edge(x,A[k],A[l]) for k,l in combinations(set(range(4))-{j},2))]
    def cost(x,y,a):
        if not a:return 0
        w=Q(35,100)
        for z in range(13):
            if not pg_edge(x,y,z):continue
            n=sum(len(swaps(base,b)) for b in (x,y,z))
            if not n:continue
            w+=Q(947,10000)*Q(3,n)*sum(bool(a&~(1<<j)) for b in (x,y) for j in swaps(base,b))
        for j in range(4):
            if (a>>j&1) and pg_edge(x,y,base[j]):
                c=[]
                for b in range(13):
                    if j not in swaps(base,b):continue
                    B=list(base);B[j]=b
                    c.append(Q(1,sum(len(swaps(B,z)) for z in (x,y,base[j]))))
                w+=3*(Q(8,100)*sum(c)+Q(235,1000)*max(c))
        if {bin(code(base,b)).count("1") for b in (x,y)}=={4,5}:
            w+=Q(6*80**2,425000)
        return w
    for u in range(64):
        for v in range(64):
            x,y=col.get(u),col.get(v)
            value=goal
            if x is None:
                value-=Q(1,10000)
                if y is not None:
                    value-=Q(25,1000)
            if x is not None and y is not None:
                value-=14*(Q(x==y)-Q(1,13))
                predicted=sum(pg_edge(k,x,y)<<i for i,k in enumerate(base))
                ignore=sum(int(k==x==y)<<i for i,k in enumerate(base))
                def score(q):
                    diff=(q^predicted)&~ignore
                    return int((value-cost(x,y,diff))*s//1)
                T[u,v]=[score(q) for q in range(16)]
            else:
                T[u,v]=[(value*s)//1]*16
    return T

def hyper(c,bridge,frame=False):
    tableF=frame_table(c["scale"]) if frame else None
    reg=Counter()
    for t,x in c["reg"]:
        require(0<=t<16 and x%p.denominator==0)
        reg[t]+=x
    ball=c["ball"]
    require(ball>=0 and ball%p.denominator==0)
    bp=ball*p.numerator//p.denominator
    pivot=c["pivot"]
    require(pivot>=0 and pivot%p.denominator==0)
    pu=pivot*p.numerator//p.denominator
    star=c["star"]
    require(star>=0 and star%20000==0)
    if frame: require(star%NEW_L.denominator==0)
    R=[[[0]*64 for i in range(64)] for j in range(16)]
    for t,data in c["full"]:
        require(0<=t<=4)
        M=square(data,64)
        for i in range(64):
            for j in range(64):
                R[(1<<t)-1][i][j]+=M[i][j]
    # Score is the contribution to the residual on a labelled six-sample.
    # All denominators of cuts divide 3600 * 100^2.
    unit=36000000
    table=[[0]*65536 for _ in range(16)]
    for (r,i,a,b),W in clique_cuts(c).items():
        for q in range(16):
            X=bit(q,0)
            if i==0:
                t=Q(a-1,a)-X
            else:
                Y=bit(q,i)
                t=(1-X)*(1-Y)+Q(1-X,b)-Q(2,a*b)
            mul=t*(unit//10000)
            require(mul.denominator==1)
            for j,w in enumerate(W):
                if w:
                    table[q][16*j+r]-=w*mul.numerator
    lab=[four_groups(k) for k in range(5)]
    dim={('e',0):8,('e',1):8,('pair',):12}
    for k,L in enumerate(lab):
        dim['4',k]=max(L)+1
    A={tuple(key):square(data,dim[tuple(key)]) for key,data in c['H']}
    require(set(A)==set(dim))
    # If u or v is a four-root extension, its low three bits are the
    # corresponding extension of the first three roots.
    def pair(t):
        return bit(t,0)+bit(t,1)+3*bit(t,2)+6*bit(t,3)
    links=[triple(0,i+1,j+1) for i,j in pairs(5)]
    require(links[-1]==16)
    for t in range(65536):
        r=t&15
        u,v=(t>>4)&63,t>>10
        z=-R[r][u][v]-A['e',r&1][r>>1][u&7]
        if r in (0,1,3,7,15):
            k=(0,1,3,7,15).index(r)
            z-=A['4',k][lab[k][u]][lab[k][v]]
        mass=0
        if r==3 and (u&7)==1 and (v&7)==1:
            # E345 has coefficient 1-E235/20 on the star.
            mass+=ball+star-(star//20)*bit(v,5)
            z-=star*NEW_L.numerator//NEW_L.denominator if frame else (star//20000)*12419
            if u&24:
                z-=(star//20)*3
            z-=bp
        # In N(01), R_ij means neither 0ij nor 1ij is an edge.
        # 2,3,4 all in N(01), 23 and 24 both in R.
        if r==3 and (u&7)==1:
            if (u&24)==0:
                z+=bit(u,5)*pivot-pu
            else:
                z-=3*pivot
        z+=reg[r]*p.numerator//p.denominator
        first=pair(r)
        m=sum(bit(t,l)<<j for j,l in enumerate(links[:-1]))
        for q in range(16):
            second=bit(u,0)+bit(v,0)+3*bit(q,0)+6*bit(q,1)
            missing=1023-(m+(bit(q,0)<<9))
            table[q][t]+=unit*(z+mass*bit(q,3)-reg[r]*bit(q,0)
                               -A['pair',][first][second]+bridge[missing]
                               +(tableF[u,v][q] if frame and r==15 else 0))
    # Sum over the 720 relabellings for every orbit. Repeated copies
    # are included even for a triple system with nontrivial automorphisms.
    def expand(cols):
        L=[0]
        for t in cols:
            L=L+[j+t for j in L]
        return L
    permutations6=[]
    for pm in permutations(range(6)):
        cols=[1<<triple(pm[i],pm[j],pm[k]) for i,j,k in triples]
        permutations6.append((expand(cols[:10]),expand(cols[10:])))
    unseen=bytearray([1])*(1<<20)
    scores={}
    for t in range(1<<20):
        if not unseen[t]:
            continue
        s=0
        for low,high in permutations6:
            word=low[t&1023]+high[t>>10]
            unseen[word]=0
            s+=table[word>>16][word&65535]
        scores[t]=s
    require(len(scores)==2136 and not any(unseen))
    return scores

goal=Q(52,10**6)
NEW_L=Q(9,14)-Q(27,1220)+Q(1,10**6)
def verify(c,local=False,frame=False,inner=False):
    global rank,p,ordinary
    rank=4
    ordinary=Counter()
    check_types(c)
    p=Q(*c["p"])
    require(sum((local,inner,frame))==1)
    require(p==(Q(642858,1000000) if local else Q(9,14)))
    s=c["scale"]
    require(s>0 and s%p.denominator==0)
    y=c["objective"]
    if local:
        require(y==s and s%20000==0 and c['density']>=0)
        require(not c["link_reg"] and not c["reg"] and c["ball"]==c["pivot"]==c["star"]==0)
        add_link(0,0,0,s*12419//20000-s*p.numerator//p.denominator)
        for t in (0,4):
            add_link(0,3,t,s//20)
        y-=c['density']
    if inner:
        require(not local and not frame and not c["reg"] and not c["link_reg"])
        require(y==s and s%20==0 and c["density"]>=0 and c['variance']>=0)
        def exact(x):
            require(x.denominator==1)
            return x.numerator
        add_link(0,0,0,exact(s*(NEW_L-p)))
        for t in (0,4):
            add_link(0,3,t,s//20)
        u=c["variance"]
        y-=c["density"]+u
        # Extra +5u/8 E (d_x-p)^2
        b=Q(5*u,8)
        add_link(0,0,0,exact(b*(p*p-2*p)))
        add_link(0,2,1,exact(2*b*p))
        for t in choices(30):
            add_link(0,4,t,exact(b))
    require(y%p.denominator==0)
    add_link(0,0,0,y*p.numerator//p.denominator-y)
    add_link(0,2,1,y)
    for n,m,x in c['link_reg']:
        require(x%p.denominator==0 and 0<=m<=full(n))
        add_link(0,n,m,x*p.numerator//p.denominator)
        for h in choices(full(n+2)^full(n)^(1<<pos(n,n+1))):
            add_link(0,n+2,h|m,-x)
    bridge=link_terms(c)
    scores=hyper(c,bridge,frame)
    # For each k>0 the labelled link events, multiplied by their
    # distinct orbit sizes, are disjoint. Include zero for omitted orbits.
    lower=Counter()
    for (k,n,m),x in ordinary.items():
        if k==0:
            lower[0]=x
        elif x<0:
            mult=comb(k,n)*len(set(rename(m,pmt) for pmt in permutations(range(n))))
            lower[k]=min(lower[k],Q(x,mult))
    h=Q(min(scores.values()),720*36000000)
    gap=(sum(lower.values())+h)/s
    print("Parameter",p,"scale",s)
    print("Link events",len(ordinary),"six-position orbits",len(scores))
    print("PSD blocks",sum(len(c[j]) for j in ("link","H","full")),
          "clique inequalities",len(c["cuts"]))
    print("Link contribution",Q(sum(lower.values()),s))
    print("Six-position contribution",h/s)
    print("Certified residual lower bound",gap)
    require(gap>0)
    print("PASS")
    return gap

if __name__=="__main__":
    check_geometry()
    def certificate(filename):
        return json.loads(Path(__file__).with_name(filename+".json").read_text("utf8"))
    require(verify(certificate("local"),local=True)==Q(2556473961602735255697,312500000000000000000000000))
    require(verify(certificate("inner"),inner=True)==Q(293449659232166580004269,1494500000000000000000000000000))
    require(verify(certificate("frame"),frame=True)==Q(1889983459174067169190516843,2303437500000000000000000000000000))



