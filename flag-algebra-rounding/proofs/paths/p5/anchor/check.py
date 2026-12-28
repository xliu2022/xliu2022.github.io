"""Independent integer check of the five-cycle partition inequality."""
from check8 import check,UNIT,SCALE,Fraction

def test():
    graphs,scores,limit=check()
    assert len(graphs)==12346
    from check8 import pairs, encode, edge, pathcodes
    from itertools import combinations as choose, permutations as perms
    from pathlib import Path as FilePath
    import json as js
    lam,eta,sigma,beta=map(Fraction,js.loads(FilePath(__file__).with_name("rates.json").read_text()))
    assert min(lam,eta,sigma,beta)>0
    best=None
    minsl=None
    worst=None
    zmax=None
    V=[set(s) for s in choose(range(6),3)]
    mark=(0,1,8,9,5)
    def adj(i,j):return int(len(V[i]&V[j])==2)
    tab={}
    for i in range(20):
        w=sum(adj(i,t)<<a for a,t in enumerate(mark))
        tab[w]=i
        if i in mark:tab[w+(1<<mark.index(i))]=i
    assert len(tab)==25
    cycles={}
    for p in perms(range(5)):
        k=sum(edge(i,j) for i,j in zip(p,p[1:]+p[:1]))
        order=[tab.get(sum(((w>>t)&1)<<i for i,t in enumerate(p)),-1) for w in range(32)]
        # Check cost invariance under all possible choices of cycle orientation.
        if k in cycles:
            old=cycles[k]
            assert [(u<0) for u in old]==[(u<0) for u in order]
            f=dict(zip(old,order))
            assert len(f)==len(set(f.values()))==21 and [f[x] for x in old]==order
            assert all(adj(i,j)==adj(f[i],f[j]) for i,j in choose(range(20),2))
        cycles[k]=order
    assert len(cycles)==12
    sets=[(pairs(p),[(j,[edge(i,j) for i in p])for j in range(8) if j not in p]) for p in choose(range(8),5)]
    paths=pathcodes(5)
    scale=UNIT*SCALE**2
    assert all(adj(mark[j],mark[k])==int((k-j)%5 in (1,4)) for j,k in choose(range(5),2))
    lo=Fraction(720,7619)
    low=Fraction(100)
    for ix,G0 in enumerate(graphs):
        g=int(G0)
        C=M=E=U=P=0
        for mask,other in sets:
            sub=encode(g,mask)
            P+=int(sub in paths)
            if sub not in cycles:continue
            C+=3
            codes=[(j,cycles[sub][encode(g,z)]) for j,z in other]
            U+=sum(i<0 for j,i in codes)
            for (j,i),(k,t) in choose(codes,2):
                if min(i,t)<0:continue
                M+=20*(i==t)-1
                E+=int(i!=t and int(bool(g&edge(j,k)))!=adj(i,t))
        n,d=scores[ix]
        term=Fraction(n,scale)+(lam*E+eta*U+sigma*M/20-beta*C)/168
        bound=term/Fraction(d,scale)
        slack=lo*Fraction(d,scale)-term
        if minsl is None or slack<minsl:minsl=slack; imin=ix
        if best is None or best<bound:best=bound; ibest=ix
        if C>0:
            z=(beta-168*slack/C)/lam
            if worst is None or worst<z:worst=z; iworst=ix
        elif zmax is None or zmax< -slack:zmax=-slack
    from audit import audit
    audit(graphs,scores,scale,[0,256,4343,7711,12345,ibest,iworst,imin])
    print("Maximum ratio",best,float(best))
    print("Trial limit",limit,float(limit))
    print("Minimum slack at conjectured density",minsl,float(minsl))
    print("Worst conditional ratio",worst,float(worst))
    print("Maximum excess without a cycle",zmax,float(zmax))
    print("Conditional coefficients",lam/lam,eta/lam,sigma/lam,beta/lam)
    assert best<limit<lo and minsl>0 and worst<beta/lam and zmax<0
    n=10**14
    assert limit==Fraction("0.094500587534")
    assert (lo*(1-Fraction(10,n))-limit)*Fraction(6,25)>Fraction(20,n)
    assert eta/lam>=Fraction(".28") and sigma/lam>=Fraction("1.08")
    assert beta/lam==Fraction(".000223")<Fraction(".000225")
    print("PASS",len(graphs),"eight-vertex inequalities.")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    test()

