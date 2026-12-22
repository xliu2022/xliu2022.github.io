"""Sharp adjacent swap test with two deterministic support points at the same abscissa."""
from root import *
from collections import defaultdict
def states(n):
    return [(p,i,j,k) for p in permutations(range(n)) for i in range(n+1) for j in range(n+1) for k in range(j,n+1)]
def substate(t,u):
    p,i,j,k=t
    return (std(tuple(p[h]for h in u)),sum(h<i for h in u),sum(p[h]<j for h in u),sum(p[h]<k for h in u))
def tagged(h,n):
    p,x,a,b=h
    y=[a,b][n]
    q=[2*j for j in p];q.insert(x,2*y-1)
    return std(tuple(q)),x
def swap(t):
    p,x,a,b=t
    def ok(y,z):
        # a,b are ranks in the free sample
        seq=[3*h for h in p]
        seq[x:x]=[y,z]
        return int(std(tuple(seq))==target)
    return ok(3*a-2,3*b-1)-ok(3*b-1,3*a-2)-int(x==1 and a<=p[1]<p[0]<b)
def joint(f):
    q=f['Qfac'].tolist()
    assert len(q)==240*6+24+36 and min(q)>=0
    a,b=f['Qlinks'].tolist()
    assert len(a)==len(b)==600
    keys=states(0)+states(2)
    pos={q:i for i,q in enumerate(states(2))}
    big={q:i for i,q in enumerate(states(3))}
    G={};L={}
    for k in (0,2):
        m=(4+k)//2;items=defaultdict(list)
        for t in states(m):
            for r in combinations(range(m),k):
                items[substate(t,r)].append((t,r))
        for s,v in items.items():
            G[s]=fac(f,'J%d'%keys.index(s),len(v))
            L[s]={e:i for i,e in enumerate(sorted(v))}
    maxv=None
    for u in states(4):
        p,x,y,z=u
        V=0;H=0
        for i,l in enumerate([a,b]):
            o,j=tagged(u,i)
            V+=420*E*l[120*j+ranks[o]]
        for j in range(4):
            s=substate(u,tuple(i for i in range(4)if i!=j))
            X,Y,Z=[int(v)for v in (j<x,p[j]<y,p[j]<z)]
            v=[100*X-18,28-100*X,100*(Y-X),72-100*Y,100*Z-72,100*(X+Z-1)]
            V+=105*(E//100)*sum(q[6*big[s]+i]*e for i,e in enumerate(v))
            for r in range(2):
                d=1440+4*(X+2*Y+2*Z)+2*r
                c=E*int(tagged(s,r)[0]==target)
                V+=105*((c-lo)*q[d]+(hi-c)*q[d+1])
        for i in combinations(range(4),2):
            s=tuple(j for j in range(4)if j not in i)
            V-=35*E*q[1464+pos[substate(u,i)]]*swap(substate(u,s))
        for k in (0,2):
            for r in combinations(range(4),k):
                s=substate(u,r)
                def lab(a):
                    v=tuple(sorted(r+a))
                    return L[s][substate(u,v),tuple(v.index(j) for j in r)]
                tail=tuple(i for i in range(4)if i not in r)
                for a1 in combinations(tail,len(tail)//2):
                    a2=tuple(i for i in tail if i not in a1)
                    H+=(70 if k==0 else 35)*G[s][lab(a1)][lab(a2)]
        term=V*T+E*H
        if maxv is None or term>maxv:maxv=term
    return 4*maxv
def test_tie(path):
    f=dict(np.load(path,allow_pickle=False));assert all(k.dtype==np.int64 for k in f.values())
    l=[]
    for i in '01':
        L=f['link'+i].tolist()
        assert len(L)==120 and all(L[ranks[p]]==L[ranks[rotation(p)]]for p in permutations(range(5)))
        l.append(L)
    weights=[a+b for a,b in zip(*l)]
    g=global_part(f,weights)
    h=joint(f)
    vals=[g,h]
    for j in '01':
        data={k[1:]:a for k,a in f.items() if k.startswith(j+'R')}
        data.update(roles=f['roles'+j],bounds=np.empty((0,600)),Qlinks=f['Qlinks'][int(j)])
        vals.append(rooted(data,l[int(j)],'tied',0))
    print('joint',vals,'sum',sum(vals),'denom',1680*E*T*T)
    assert sum(vals)<0
    print('PASS double pivot and projected hosts')
if __name__=='__main__':test_tie(sys.argv[1])
