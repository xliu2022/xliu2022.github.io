"""Check the completion graph argument and the classifications with repeated parts."""
from pairs import *
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Enable assertions")

def spectral():
    assert np.all(J.sum(axis=1)==9)
    B=45*np.eye(20,dtype=np.int64)-5*J@J+18*np.ones((20,20),np.int64)
    assert np.all(B@B==40*B)
    tags={0:{3:0,5:1,6:2},1:{1:0,2:0,4:1,5:2,6:2},3:{0:0,2:1,4:2}}
    signs={0:set(),1:{(0,1)},3:{(0,1),(0,2)}}
    for r in tags:
        for g in P:
            if g&7!=r:continue
            a,b=tags[r][(g>>3)&7],tags[r][(g>>6)&7]
            assert a!=b and ((g>>9)&1)==int(tuple(sorted((a,b))) in signs[r])
    v=F(29,100)
    sq=F(1,20)+(v/20)**2
    assert F(11,30)+3*sq-F(1,20)+(v/20)**2+F(1,1000)<F(1,2)
    assert F(225,1000)+F(65,100)**2/F(35,10)<F(346,1000)
    assert F(346,1000)+4*sq-F(1,20)+F(1,1000)<F(1,2)
    assert 72*(40+v*v)<54**2
    print('PASS. Three completion graphs, spectral identity and both strict probability bounds.')

def edge(g,i,j):
    return (g>>bit(i,j))&1

def shape(p):
    return tuple(sorted(Counter(p).values(),reverse=True))

def repeated():
    # Root 0 is external. Vertices 1..4 have part indices p[0]..p[3].
    for g in P:
        for mask in range(1,31):
            S=[i for i in range(5) if mask>>i&1]
            if len(S)<2:continue
            assert any(len({edge(g,i,j) for j in S})>1 for i in range(5) if i not in S)
        for p in product(range(4),repeat=4):
            lab=sorted(set(p))
            classes={k:[a+1 for a in range(4) if p[a]==k] for k in lab}
            if any(len({edge(g,i,j)for i in classes[u]for j in classes[v]})>1 for u,v in combinations(lab,2)):continue
            s=shape(p)
            if s==(2,1,1):
                u=next(k for k in lab if len(classes[k])==2)
                a,b=classes[u]
                assert edge(g,0,a)!=edge(g,0,b)
                c,d=sorted([classes[k][0] for k in lab if k!=u],key=lambda i:edge(g,0,i))
                assert edge(g,0,c)==0 and edge(g,0,d)==1
                assert edge(g,a,d)==0
                assert (edge(g,a,b),edge(g,a,c),edge(g,c,d)) in [(0,1,0),(1,0,1)]
            elif s==(3,1):
                u=next(k for k in lab if len(classes[k])==3)
                c=next(classes[k][0] for k in lab if k!=u)
                assert edge(g,0,c)==1 and all(not edge(g,a,c) for a in classes[u])
                assert sum(edge(g,0,a) for a in classes[u])==1
                assert sum(edge(g,a,b) for a,b in combinations(classes[u],2))==2
                i=next(a for a in classes[u] if edge(g,0,a))
                assert sum(edge(g,i,b) for b in classes[u] if b!=i)==1
            elif s==(2,2):
                assert all(edge(g,*classes[k]) and sum(edge(g,0,i) for i in classes[k])==1 for k in lab)
                assert not edge(g,classes[lab[0]][0],classes[lab[1]][0])
            else:assert s in [(4,),(1,1,1,1)]
    print("PASS. Primeness and all repeated-part cases in 60 labeled paths.")

def reversed_edge():
    # Check which extra terms remain after the two principal 2+1+1 cases.
    for c in range(3):
        i=0;j=next(a for a in range(1,20) if dist(0,a)==c)
        extra=Counter()
        for tail in product(range(20),repeat=3):
            p=(j,)+tail
            s=shape(p)
            if s==(1,1,1,1):continue
            ok=[g^1 for g in board((0,)+p) if (g^1) in P]
            if not ok:continue
            if s==(2,1,1):
                k=next(x for x in p if p.count(x)==2)
                if k==j:continue
                assert k==i and c<2
                ia,ib=[a+1 for a in range(4) if p[a]==i]
                assert all(edge(g,0,ia)!=edge(g,0,ib) and edge(g,ia,ib) for g in ok)
                extra['twins']+=1
            elif s==(3,1) and p.count(j)==3:
                assert c<2
                a,b=[k+1 for k in range(1,4) if p[k]==j]
                assert all(edge(g,1,a)!=edge(g,1,b) for g in ok)
                extra['endpoint']+=1
            else:extra[s]+=1
        assert extra['twins']<=3*[9,5,0][c]
        assert extra['endpoint']<=30*int(c<2)
        assert extra[(2,2)]<=3 and extra[(3,1)]<=1 and extra[(4,)]<=1
        assert F(extra['twins']+extra['endpoint'],2)+5<=[35,28,5][c]
        print('PASS. Intersection',c,'remaining ordered part assignments',dict(extra))

if __name__=='__main__':
    spectral()
    repeated()
    reversed_edge()
