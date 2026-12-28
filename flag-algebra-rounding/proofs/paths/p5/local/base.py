from pairs import *
import math
def terms(c,z,mode):
    i=0
    j=next(w for w in range(1,20)if dist(0,w)==c)
    w=list(map(int,J[0]));w[0]=z
    rr=Counter()
    for g in combinations([k for k in range(20) if k!=j],3):
        a=(j,)+g
        h=sum(int(J[x,y])<<bit(b+1,d+1) for (b,x),(d,y) in combinations(enumerate(a),2))+sum(w[x]<<bit(0,b+1)for b,x in enumerate(a))
        rr[g]+=6*(int(h in P)-int((h^1) in P))
    for k in range(20):
        if k==j or J[j,k] or not w[k]:continue
        for a in range(20):
            if ((J[j,a] and not J[k,a]) if not mode else (a!=j and not J[j,a] and J[k,a])) and not w[a]:rr[tuple(sorted((k,j,a)))]-=6
    return rr
def tab(c,z,mode):
    r=terms(c,z,mode)
    K=[Counter()for i in range(4)]
    for x,v in r.items():
        for d in range(4):
            for p in combinations(x,d):K[d][p]+=v
    g=list(K[1].values())
    gg=20*sum(v*v for v in g)-sum(g)**2
    return sum(r.values()), gg, sum(v*v for v in K[2].values()),sum(v*v for v in K[3].values())
def main():
    assert T[0]=={0,1,2}
    for c,z,mode in product(range(3),range(2),range(2)):
        m,a,b,d=tab(c,z,mode)
        g,u,h,k=[(756,572,269,43),(372,315,188,37),(192,341,164,34)][c]
        assert m>=g and a<=20*u*u and b<=2*h*h and d<=6*k*k
        print("Cubic verified",c,z,mode,m,a,b,d)
    # Number of unordered pairs completing each fixed triple in the template.
    largest=0
    for w in combinations(range(20),3):
        tot=0
        for rest in combinations(set(range(20))-set(w),2):
            p=w+rest
            g=sum(int(J[p[i],p[j]])<<bit(i,j)for i,j in combinations(range(5),2))
            tot+=int(g in P)
        largest=max(largest,tot)
    assert largest==36
    print("Maximum triple completions",largest)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    main()
