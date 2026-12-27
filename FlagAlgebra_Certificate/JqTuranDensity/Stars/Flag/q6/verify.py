"""Exact certificate check for the strict upper bound on pi(J_8).
Run python -I verify.py next to cert6.json. Requires only the standard library.
The JSON payload consists of integer multipliers, square matrices and masks.
Every identity, sign and scalar comparison is checked without tolerances.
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

def move(v,p):
    return sum(bit(v,i)<<j for i,j in enumerate(p))

@lru_cache(None)
def pattern(n,m):
    return min(rename(m,p) for p in permutations(range(n)))

@lru_cache(None)
def marked(n,m,col):
    return min((rename(m,p),move(col,p)) for p in permutations(range(n)))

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

def add_link(r,n,m,x):
    require(0<=r<=rank and 0<=m<=full(n))
    if r+independent_number(n,m)>rank:
        return
    # The r clique vertices and all isolated vertices of the nonedge
    # pattern are exchangeable. Remove them and remember the total size.
    L=[i for i in range(n) if any(adj(m,i,j) for j in range(n) if i!=j)]
    t=sum(adj(m,L[i],L[j])<<h for h,(i,j) in enumerate(pairs(len(L))))
    ordinary[r+n,len(L),pattern(len(L),t)]+=x

def add_mark(n,m,col,x):
    require(0<=m<=full(n) and 0<=col<=allbits(n))
    colors[(n,)+marked(n,m,col)]+=x

def event(n,mask,m,cmask,col,x):
    # mask and cmask identify constrained pairs and constrained vertex marks.
    require((m&mask)==m and (col&cmask)==col)
    require(0<=mask<=full(n) and 0<=cmask<=allbits(n))
    for h in choices(full(n)^mask):
        for b in choices(allbits(n)^cmask):
            add_mark(n,m|h,col|b,x)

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

def marked_terms(c):
    for n,m,x in c["forget_marks"]:
        event(n,full(n),m,0,0,x)
        add_link(0,n,m,-x)
    for n,m,col,x in c["marked_extend"]:
        add_mark(n,m,col,x)
        event(n+1,full(n),m,allbits(n),col,-x)
    for a,u,col,flags,data in c["marked"]:
        require(0<=col<=allbits(a) and 0<=u<=full(a))
        A=square(data,len(flags))
        for i,f in enumerate(flags):
            for j,g in enumerate(flags):
                x=-A[i][j]
                if not x:
                    continue
                n,mask,m=flag_product(a,u,f,g)
                require(0<=f[2]<=allbits(f[0]) and 0<=g[2]<=allbits(g[0]))
                w=col+(f[2]<<a)+(g[2]<<(a+f[0]))
                event(n,mask,m,allbits(n),w,x)
    for n,m,col,x in c["mass"]:
        require(x>=0)
        add_mark(n,m,col,-R*x)
        event(n+1,full(n),m,allbits(n+1),col+(1<<n),x)
    # Each of the 32 events fixes the link pattern on 3 vertices
    # and all marks, with the first vertex marked. They are disjoint.
    events=set()
    for m,col,x in c["soft"]:
        require(0<=m<8 and 0<=col<8 and col%2==1)
        require((m,col) not in events)
        events.add((m,col))
        require(0<=x<=lam*c['partition'])
        add_mark(3,m,col,-cap*x)
        event(4,7|(1<<pos(0,3)),m,7,col,x)
    require(len(events)==32)

def moment(k,t,x):
    # E[1_{mark=t} h^k], first sampled vertex paired with the link root.
    mask=sum(1<<pos(0,i) for i in range(1,k+1))
    event(k+1,mask,0,1,t,x)

def target(c):
    s,y=c["scale"],c["gap"]
    require(type(s)==int and type(y)==int and s>0 and y>0)
    # -s (e + p E r^2 - p)
    add_link(0,0,0,s*(p-1))
    add_link(0,2,1,s)
    event(2,0,0,3,3,-s*p)
    # -y (D+Z+P), followed by a zero event on nontransitive marks below.
    add_link(0,0,0,-y*(tau+rho**2))
    add_mark(1,0,1,2*y*(tau+rho))
    event(2,0,0,3,3,-y*(tau+1))
    event(2,1,0,3,0,y)
    event(2,1,0,3,1,-y)
    # Add s*kappa * (V - alpha Z) to the residual.
    z=s*kappa
    add_link(0,0,0,z*(e0**2-2*e0-alpha*rho**2))
    add_link(0,2,1,z*2*e0)
    for pattern4 in choices(full(4)^(1<<pos(0,1))^(1<<pos(2,3))):
        add_link(0,4,pattern4,z)
    add_mark(1,0,1,z*2*alpha*rho)
    event(2,0,0,3,3,-z*alpha)
    # The class constraint rho E r - E r^2 + beta P.
    x=c["variance"]
    require(x>=0)
    add_mark(1,0,1,-x*rho)
    event(2,0,0,3,3,x)
    event(2,1,0,3,1,-x*beta)
    # Cubic partition inequality on separated pairs.
    x=c["partition"]
    require(x>=0)
    for k,b in enumerate([-ell*h0**2,h0**2+2*ell*h0,-2*h0-ell,1]):
        moment(k,0,-x*b)
    T=square(c["codegree"],2)
    for i,j in ((0,0),(0,1),(1,0),(1,1)):
        moment(i+j+1,1,-T[i][j])
    # A triple inside one class cannot be an edge.
    event(2,1,0,3,3,c["no_internal"])

triples=sorted(combinations(range(6),3),key=lambda a:a[::-1])
def triple(i,j,k):
    return triples.index(tuple(sorted((i,j,k))))

@lru_cache(None)
def four_name(r,e):
    def rename_triples(p):
        return sum(bit(e,b)<<triple(p[i],p[j],p[k])
                   for b,(i,j,k) in enumerate(triples[:4]))
    return min((rename(r,p),rename_triples(p)) for p in permutations(range(4)))

def four_terms(c):
    cols=Counter()
    for m,t,x in c["marked_to_four"]:
        add_mark(3,m,t,-x)
        cols[m,t]+=x
    row=Counter()
    for e,x in c["four_to_six"]:
        require(0<=e<=15)
        row[e]+=x
    for r in range(64):
        L=sum(adj(r,0,i)<<(i-1) for i in range(1,4))
        for e in range(16):
            if any(bit(e,k) and all(adj(r,i,j) for i,j in combinations(B,2))
                   for k,B in enumerate(triples[:4])):
                continue
            value=cols[7^(e&7),L]+row[e]
            if (L&3)==3 and not adj(r,1,2):
                value+=c["transitive"]-c["gap"]
            four[four_name(r,e)]+=value
    return row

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

def hyper(c,bridge,row):
    # Score is the contribution to the residual on a labelled six-sample.
    # All denominators of cuts divide 25200 * 100^2.
    unit=252000000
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
        z=-row[r]-A['e',r&1][r>>1][u&7]
        if r in (0,1,3,7,15):
            k=(0,1,3,7,15).index(r)
            z-=A['4',k][lab[k][u]][lab[k][v]]
        first=pair(r)
        m=sum(bit(t,l)<<j for j,l in enumerate(links[:-1]))
        for q in range(16):
            second=bit(u,0)+bit(v,0)+3*bit(q,0)+6*bit(q,1)
            missing=1023-(m+(bit(q,0)<<9))
            table[q][t]+=unit*(z-A['pair',][first][second]+bridge[missing])
    # Sum over the 720 relabellings for every orbit. Repeated copies
    # are included even for a triple system with nontrivial automorphisms.
    def expand(cols):
        L=[0]
        for t in cols:
            L=L+[j+t for j in L]
        return L
    permutations6=[]
    for p in permutations(range(6)):
        cols=[1<<triple(p[i],p[j],p[k]) for i,j,k in triples]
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

def verify_centers():
    """Sum the ordered contribution over all choices of center and orientation.
    fg[j] multiplies f(h_j), loss[j] multiplies -lambda*(h_j-cap)_+.
    A short pair has zero loss because t < cap.
    """
    for mask in range(8):
        fg=[0]*3
        loss=[Q(0)]*3
        for x,y,z in permutations(range(3)):
            if not adj(mask,x,z):
                continue
            j=pos(x,y)
            if not adj(mask,y,z):
                fg[j]+=1
            elif not adj(mask,x,y):
                loss[j]+=Q(1,2)
        count=sum(bit(mask,j) for j in range(3))
        for j in range(3):
            short=bit(mask,j)
            require(fg[j]==int((count==1 and not short) or (count==2 and short)))
            require(loss[j]==int(count==2 and not short))

def verify_partition_constants():
    verify_centers()
    require(0<rho<R<1 and 0<ell<t<cap<h0)
    require(p==tau*(1-rho)/(1+rho))
    require(p*rho<t and p>2*t and p>tau*(1-R)**2+2*t*R)
    require(0<=kappa*eta<1)
    require(e0==tau*(1-rho)**2 and e0==(1-rho)*h0)
    require(3*Q(1,2)-3*Q(1,2)**2-Q(1,2)**3==Q(5,8))
    require(0<p<=1 and Q(8,5)>p and 2*R==beta*(1-R)*(tau+p))
    require(0<t<p and t<h0 and lam>0)
    def f(x):
        return (x-ell)*(h0-x)**2
    def upper(x,y,z):
        # Test p - (p-x)(p-y)/p + sqrt(x(2p-x)y(2p-y))/p <= z.
        w=p*(z-x-y)+x*y
        return w>=0 and w*w>=x*y*(2*p-x)*(2*p-y)
    boxes=0
    depth=0
    def cover(x,y,d,k):
        nonlocal boxes,depth
        boxes+=1
        depth=max(depth,k)
        # Cover the entire closed square [x,x+d] times [y,y+d].
        if upper(x+d,y+d,t):
            return
        low=min(f(x),f(x+d))+min(f(y),f(y+d))
        if low>=0 and upper(x+d,y+d,cap+low/lam):
            return
        require(k<16)
        half=d/2
        for a in (x,x+half):
            for b in (y,y+half):
                cover(a,b,half,k+1)
    cover(Q(0),Q(0),t,0)
    print("Partition squares",boxes,"maximum depth",depth)

def check(label,d):
    neg=[k for k,v in d.items() if v<0]
    zero=sum(v==0 for v in d.values())
    print(label, "coefficients",len(d),"zero",zero,"negative",len(neg),flush=True)
    if neg:
        print("First negative coefficient",neg[0],d[neg[0]])
    require(not neg)

def setup(q):
    global rank,p,tau,rho,t,R,ell,h0,cap,lam,kappa,e0,alpha,beta,eta
    global ordinary,colors,four
    require(q == 6)
    rank=q+1
    M=q*q+q+1
    p,tau,rho=Q(q*q,M+1),Q(q,rank),Q(1,M)
    h0=Q(q*q,M)
    e0=p*(1-rho**2)
    t,ell,cap,lam=Q(61,200),Q(2,25),Q(73,200),Q(3,20)
    R=Q(37,1000)
    kappa=0
    alpha=p**2*(R+rho)**2
    beta=2*R/((1-R)*(tau+p))
    eta=2*p*rho**2+(Q(8,5)-p)*R**2
    ordinary,colors,four=Counter(),Counter(),Counter()

def quantitative_gap(delta,gamma):
    eps=Q(1,10**6)
    require(p-eps>max(2*t,tau*(1-R)**2+2*t*R))
    require(tau*(tau-p+eps)/(tau+p-eps)<t)
    require(delta==Q(2365341834841,10**14) and 0<=gamma<Q(52,1000))
    C=R/((1-R)*(tau+p))
    require(C<Q(23,1000) and beta==2*C)
    require((1+Q(52,1000)*Q(23,1000))/delta<43)
    require(87/((1-R)*(tau+p)) < 54)
    z0,z=Q(47,10000),Q(26,10000)
    require(2*54*eps/rho < z0 < rho)
    require(54*eps/(rho-z0/2)<z)
    require((tau+p)*(1-rho)==2*p)
    require(43*eps+p*z*z < 49*eps)
    require((rho/(rho-z/2))**3 < Q(119,100))
    loss=eps+(3*z**2+z**3)/2+Q(119,100)*49*eps
    require(loss<70*eps<6*rho**3)
    require(tau*42**2/2 == 756 and p*(1-rho**2)==6*10836*rho**3)
    print("Defect sum < 43 epsilon. Rounding error < 0.0026")
    print("Loss upper bound",loss,"< 6/43^3 =",6*rho**3)
    print("Order 43 sampling bounds checked. Density gap at least",eps)

def run(q):
    setup(q)
    print("Checking q =",q,"p =",p,"kappa =",kappa)
    verify_partition_constants()
    c=json.loads(Path(__file__).with_name("cert%d.json"%q).read_text("utf8"))
    require(c['q']==q)
    check_types(c)
    target(c)
    # Do not discard the balance term. It can have either sign for near optimizers.
    delta=Q(c["gap"],c["scale"])
    gamma=Q(c["variance"],c["scale"])
    print("balance multiplier =",gamma)
    quantitative_gap(delta,gamma)
    bridge=link_terms(c)
    marked_terms(c)
    row=four_terms(c)
    print("gap =",Q(c['gap'],c['scale']))
    check("Link",ordinary)
    check("Marked link",colors)
    check("Four positions",four)
    check("Six positions",hyper(c,bridge,row))
    blocks=len(c["link"])+len(c["marked"])+len(c["H"])+1
    print("PSD matrices",blocks,"weighted clique inequalities",len(c["cuts"]))
    print("PASS. All checks used exact integer or rational arithmetic.")

if __name__=="__main__":
    run(6)
