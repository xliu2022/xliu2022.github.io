"""Check the seed inequality, including coverage. Python 3.10+, numpy and g++."""
from census import *
from counts import read,sub
from product35 import product,audit_joint
from itertools import combinations
import multiprocessing as mp
from decode import all6
import math
L=Q(480,11111)
UNIT=1<<40
cert=ROOT.parent/'exact'/'final'
def table(rows):
    masks=[0,1,3,7,11,12,13,15,30,31,63]
    LOOK=np.asarray(BLOCKS[-1]['flag'])
    assert BLOCKS[-1]['t']==0
    for g in range(64):
        orbit={sum(bit(p[i],p[j]) for i,j in combinations(range(4),2) if g&bit(i,j)) for p in permutations(range(4))}
        assert min(orbit)==masks[LOOK[g]]
    H=np.array([read(s) for s in (D/'hosts.g6').read_bytes().splitlines()])
    assert len(H)==len(rows)==12346
    T=np.zeros((len(H),11,11),dtype=np.int64)
    for a in combinations(range(8),4):
        b=sorted(set(range(8))-set(a))
        T[np.arange(len(H)),LOOK[sub(H,a)],LOOK[sub(H,b)]]+=1
    assert np.all(T.sum((1,2))==70) and np.array_equal(T,T.transpose(0,2,1))
    off=sum(b['n']*(b['n']+1)//2 for b in BLOCKS[:-1])
    i,j=np.tril_indices(11)
    R=np.zeros((len(H),66),dtype='i8')
    for a,row in enumerate(rows):
        x,y=row[row[:,0]>=off].T
        R[a,x-off]=y
    assert np.array_equal(R,T[:,i,j]*576*(1+(i!=j)))
    print('PASS 70 four-set splits vs 8! ordered rootless flag products')
    return T.reshape(len(T),121).astype(object)
def vectors(obj):
    def rows(x):return all(len(a)==11 and all(type(i)==int for i in a)for a in x)
    assert rows(obj['base']) and rows(obj['aux'])
    assert all(a%10==0 for row in obj['aux']for a in row)
    return tuple(tuple(u)for u in obj['base'])+tuple(tuple(i//10 for i in a)for a in obj['aux'])
def covers(clauses):
    # A clause is a conjunction of weak sign tests. Check the disjunction.
    # If v.d >=0, any test w>=v holds.  If v.d<0, no w<=v holds.
    if not clauses:return False
    if any(not q for q in clauses):return True
    v=Counter(t for q in clauses for t in q).most_common(1)[0][0]
    le={w for q in clauses for w in q if all(i<=j for i,j in zip(w,v))}
    ge={w for q in clauses for w in q if all(i>=j for i,j in zip(w,v))}
    neg=lambda w:tuple(-x for x in w)
    # For the weak side include equality, even on the boundary.
    left=[q-ge for q in clauses]
    right=[q-{neg(w)for w in le} for q in clauses if not q&le]
    return covers(left) and covers(right)
def coverage(paths):
    obj=[json.loads(p.read_text())for p in paths]
    for side in ('H','L'):
        cs=[frozenset(vectors(j)) for j in obj if j['side'] in (side,'*')]
        # For an exact zero, the first side suffices. Efficient common-split tree.
        assert covers(cs),side
        print('PASS all sign cases on side',side,'via',len(cs),'clauses',flush=True)
def mixed(vs,mul):
    a=np.zeros((11,11),dtype=object)
    n=len(vs)
    assert mul.shape==(11*n+n*(n-1)//2,)
    for k,v in enumerate(vs):
        a+=10**5*np.outer(np.asarray(v,dtype=object),mul[11*k:11*k+11])
    h=11*n
    for k,v in enumerate(vs):
        for b in vs[:k]:
            a+=int(mul[h])*np.outer(np.asarray(v,dtype=object),np.asarray(b,dtype=object))
            h+=1
    return T44@a.ravel(),70*10**10*UNIT
def terms(path,z):
    obj=json.loads(path.read_text())
    side=obj['side'];assert side in ('*','H','L')
    rate,t,g=[obj[k]for k in ['rate','th','weight']]
    assert type(rate)==type(t)==type(g)==int and min(t,rate,g)>0 and obj['price']==[1000]*5
    vs=vectors(obj);m=len(vs);k=50+11*m+m*(m-1)//2
    co=z['cuts']
    assert co.dtype==np.int64 and co.shape==(k,) and min(co)>=0 and max(co[40:46])<UNIT and 100*int(max(co[34:46]))<7*UNIT
    co=co.astype(object)
    if side=='*':assert not co[:34].any()
    yield c[:,0].astype(object),28
    yield ((1 if side=='L' else -1)*triangle)@co[:34],56*32*UNIT
    yield role@(co[34:40]-co[40:46]),168*L.denominator*UNIT
    for x,mult in zip(M.astype(object),co[46:50]):
        r,bl,e,h,dbl=x[:,:5].T
        vec=10**7*e+5*(rate+t)*bl+g*h-10*rate*dbl-10*t*r
        yield mult*vec,28*10**7*UNIT
    yield mixed(vs,co[50:])
def audit(path):
    z=np.load(path.with_suffix('.npz'),allow_pickle=False)
    G=[]
    for j,block in enumerate(BLOCKS):
        f=z['b'+str(j)]
        assert f.dtype==np.int64 and f.shape[0]==block['n']
        G.append(gram(f))
    ts=list(terms(path,z))
    den=math.lcm(40320*UNIT*UNIT,*(d for _,d in ts))
    y=sum(x*(den//d)for x,d in ts)
    gg=np.concatenate(G)*(den//(40320*UNIT*UNIT))
    v=[int(a)+int(b[:,1].astype(object)@gg[b[:,0]])for a,b in zip(y,rows)]
    assert len(v)==12346
    gap=L-Q(max(v),den)
    print(path.stem,'margin',gap,'host',v.index(max(v)),flush=True)
    assert gap>Q(1,10**10)
    if os.getenv('P6_LOGS'):
        f=Path(os.environ['P6_LOGS'])/(path.stem+'.rows')
        f.write_text('\n'.join(map(str,[den,*v]))+'\n')
    return gap
def run():
    global c,rows,triangle,role,T44,M
    paths=sorted(cert.glob('*.json'))
    assert len(paths)==28
    coverage(paths)
    with tempfile.TemporaryDirectory()as q:
        tmp=Path(q);c,op,rows=regenerate(tmp)
        M=all6()
        with (tmp/'marks').open('wb')as out:
            subprocess.run([compile_code(tmp,'five')],input=(D/'hosts.g6').read_bytes(),stdout=out,check=True)
        other=np.loadtxt(tmp/'marks',dtype=np.int64).reshape(-1,4,10).transpose(1,0,2)
        assert np.array_equal(M,other)
        print('PASS four decoding rules vs ordered injections')
    T44=table(rows)
    t=product();audit_joint(t)
    triangle=(t.sum(axis=1)-32*t[:,3]).astype(object)
    role=L.denominator*op[:,:6].astype(object)-L.numerator*op[:,6:12].astype(object)
    with mp.get_context('fork').Pool(int(os.environ.get('P6_WORKERS','8')))as pool:info=pool.map(audit,paths)
    print('PASS',len(paths),'certificates on',12346*len(paths),'host rows, minimum margin',min(info),flush=True)
if __name__=='__main__':run()
