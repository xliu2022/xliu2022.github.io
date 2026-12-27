"""Recompute all Section 3 seven-position scores from the published integer factors.
Run with python -I frames.py beside coverage.py. The only paper input is frames.json.
Both this script and coverage.py use a separate enumeration and independent tables.
"""
import json,runpy
from pathlib import Path
from math import comb
from itertools import combinations as choose, permutations
from collections import defaultdict
import numpy as np
from numba import njit

here=Path(__file__).resolve().parent
def check(test,msg='data error'):
    if not test: raise ArithmeticError(msg)

C=json.loads((here.parent/'Stars/Flag/q2/frames.json').read_text('utf8'))
check((C['num'],C['den'],C['scale'],C['bonus'])==(1,2,10**8,[15000000000,106800000000]))
D=10**16
unit=10**12
I=np.int64
def idx(subset):
    return sum(comb(x,i+1) for i,x in enumerate(sorted(subset)))
def pos(v,k):
    return sorted(choose(v,k),key=lambda e:idx([v.index(i) for i in e]))
def ceil(a,d):
    return -((-a)//d)
def gram(rows,width,reps=1):
    if not rows: return np.zeros((width,width),dtype=I)
    check(all(len(r)==width for r in rows))
    check(max(sum(x*x for x in col) for col in zip(*rows))*reps<2**62,'Gram overflow')
    A=np.array(rows,dtype=I)
    return A.T@A
def small(t):
    check(max(abs(int(t.max())),abs(int(t.min())))<10**15,'score overflow')
    return t
def six(cover):
    # All arithmetic before the last ceiling in this table uses Python integers.
    regs=dict(zip([0,1,3,7,8,9,11,15],C['reg4']))
    pair=gram(C['pair'],12).tolist()
    four=[gram(M,64).tolist() for M in C['four']]
    cuts=defaultdict(list)
    for m,key,ws,coef in C['cuts']:
        check(min(ws)>=0 and coef>=0)
        if key=='all':
            typ,root='all',0
            code=list(range(64))
        else:
            typ,root=key
            check(typ in ['n','d'] and 1<=root<=3)
            code=[t for t in range(64) if t>>idx((0,root))&1]
        check(len(ws)==len(code))
        cuts[m].append((typ,root,dict(zip(code,ws)),coef))
    def pairid(bits):
        return sum(((bits>>i)&1)*w for i,w in enumerate([1,1,3,6]))
    check(min(C['cells'])>=0)
    hmap={0:0,1:1,3:2,7:3}
    def score(g):
        e,r,x,y,last=g&1,g&15,(g>>4)&63,(g>>10)&63,g>>16
        X=last&1
        p=pairid(r)
        t=pairid((last<<2)|((y&1)<<1)|(x&1))
        a=(2*e-1)*D+(2*X-1)*regs.get(r,0)+2*pair[p][t]
        if r+1==1<<r.bit_count(): a+=2*four[r.bit_count()][x][y]
        if (r>>1)==(x&7)==(y&7) and (r>>1) in hmap:
            a+=(1-2*(last>>3))*C['cells'][4*e+hmap[r>>1]]
        z=30000*a
        for key,k,W,mult in cuts[r]:
            weight=W.get(x,0)*W.get(y,0)*mult
            v=4-6*X if key=='all' else 3-6*X if key=='n' else 6*(1-X)*(1-((last>>k)&1))-3*X
            z+=weight*v
        return ceil(z,60000*(D//unit))
    # Average over distinct labelled images instead of all 720 permutations.
    indices=cover['codes'][cover['allowed']]
    values=small(np.fromiter((score(int(g)) for g in cover['allowed']),dtype=I))
    sums=np.zeros(len(cover['rep']),dtype=I)
    np.add.at(sums,indices,values)
    average=ceil(sums,np.bincount(indices))
    full=np.array([m.bit_count()==16 for m,n in cover['rep']],dtype=I)
    result=np.zeros((1<<20,2),dtype=I)
    result[:,0]=-10**17
    result[cover['allowed'],0]=average[indices]
    result[cover['allowed'],1]=full[indices]
    return result

def probes():
    # Each 9-bit code has two incidence vectors indexed by the missing root,
    # followed by the three incidences on the pair. Simultaneously permute the roots.
    maps=[]
    for perm in permutations(range(3)):
        def move(b): return sum(((b>>j)&1)<<i for i,j in enumerate(perm))
        def index(bits):
            a,b=sorted((move(bits),move(bits>>3)))
            return a+b*(b+1)//2+36*move(bits>>6)
        maps.append(np.array([index(k) for k in range(512)]))
    table=[]
    for rows in C['seven']:
        G=gram(rows,288,6)
        table.append(ceil(sum(G[np.ix_(v,v)] for v in maps),6*10**4))
    return small(np.array(table).ravel())

def relabel(n):
    # From the current labels to a given ordering, for every input mask.
    def table(perm,k):
        ids=np.arange(1<<comb(n,k),dtype=np.int32)
        out=ids*0
        for j,e in enumerate(pos(list(perm),k)): out|=((ids>>idx(e))&1)<<j
        return out
    return [(P,table(P,3),table(P,2)) for P in permutations(range(n))]

def cells():
    group=relabel(4)
    out=np.empty((16,2,64,64,64),dtype=I)
    check(all(v>=0 and w==0 and len(L)==len(set(L)) for k,L,v,w in C['filter']))
    check(sum(24*(v+2) for k,L,v,w in C['filter'])<10**15)
    for m in range(16):
        k=m.bit_count()
        maps=[r for p,l,r in group if l[m]==(1<<k)-1]
        block=np.zeros_like(out[m])
        for count,S,v,_ in C['filter']:
            if count!=k: continue
            for r in maps:
                ids=np.flatnonzero(np.isin(r,S))
                for e in [0,1]:
                    block[e][np.ix_(ids,ids,ids)]+=ceil((1-2*e)*v,2)
        out[m]=ceil(block,len(maps))
    return small(out.ravel())


def five(cover):
    group=relabel(5)
    # Combine Q5 and J using one chosen ordering for the pair of probes.
    data={m:(keys,rows) for m,keys,rows in C['five']}
    targets={m:(keys,rows) for m,keys,rows in C['joint']}
    lookup=np.full(1<<20,-1,dtype=np.int32)
    off=np.zeros(1024,dtype=np.int32)
    size=np.zeros(1024,dtype=np.int32)
    reg=np.full((1024,32),0,dtype=I)
    parts=[]
    offset=0
    for m,(ids,rows) in targets.items():
        stab=[r for P,t,r in group if t[m]==m]
        check(min(t[m] for P,t,r in group)==m)
        keys,Q=data[m]
        K=len(ids)
        where=np.full(1024,-1,dtype=np.int32)
        where[ids]=np.arange(K)
        aut=np.array([r[ids] for r in stab])
        lowest=aut.min(axis=0)
        a=np.array([keys.index(v) for v in lowest])
        single=ceil(gram(Q,len(keys)),10000)[np.ix_(a,a)]
        joint=gram(rows,K,len(stab))
        total=np.zeros_like(joint)
        for row in aut:
            z=where[row]
            check(np.all(np.sort(z)==np.arange(K)))
            total+=joint[np.ix_(z,z)]
        part=small(single)+small(ceil(total,len(stab)*10000))
        check(np.array_equal(part,part.T))
        parts.append(part.ravel())
        for P,t,r in group:
            original=int(t[m])
            if size[original]: continue
            off[original]=offset
            size[original]=K
            lookup[original+1024*r[ids]]=np.arange(K)
        offset+=K*K
    check(offset<2**31)
    w=np.array(C['reg5'],dtype=I)
    check(int(abs(w).max())<2**61)
    for P,t,r in group: check(np.array_equal(w[t,:],w[:,P]))
    for e in range(32):
        signs=np.array([2*((e>>i)&1)-1 for i in range(5)],dtype=I)
        reg[:,e]=small(ceil(w*signs,20000)).sum(axis=1)
    check(np.all(lookup[cover['allowed']]>=0))
    return np.concatenate(parts),lookup,off,size,reg


def recipes():
    V=list(range(7))
    jobs=[]
    for U in choose(V,6): jobs.append(pos(list(U),3))
    for A in choose(V,3):
        U=[i for i in V if i not in A]
        def probe(x,y):
            return [tuple(j for j in A if j!=i)+(z,) for z in (x,y) for i in A]+[(i,x,y) for i in A]
        for z in U[1:]:
            other=[i for i in U if i not in (U[0],z)]
            jobs.append(probe(U[0],z)+probe(*other)+[A])
    for A in choose(V,4):
        U=[i for i in V if i not in A]
        jobs.append([p+(z,) for z in U for p in pos(list(A),2)]+[tuple(U)]+pos(list(A),3))
    for A in choose(V,5):
        U=[i for i in V if i not in A]
        jobs.append(pos(list(A),3)+[p+(z,) for z in U for p in pos(list(A),2)]+[(i,*U) for i in A])
    check(len(jobs)==168)
    # Each bit lookup is split into three disjoint input chunks.
    lut=np.zeros((3,168,4096),dtype=I)
    num=np.arange(4096,dtype=I)
    for j,request in enumerate(jobs):
        for target,edge in enumerate(request):
            b,r=divmod(idx(edge),12)
            lut[b,j]+=((num>>r)&1)<<target
    return lut

@njit(boundscheck=True)
def scores(batch,perms,sixterm,pair,filter4,joint,lookup,off,size,reg):
    n=len(batch)
    result=np.zeros(n,np.int64)
    for i in range(n):
        m=batch[i]
        lo=m&4095
        mi=(m>>12)&4095
        hi=m>>24
        score=0
        full=0
        for j in range(168):
            h=perms[0,j,lo]+perms[1,j,mi]+perms[2,j,hi]
            if j<7:
                if sixterm[h,0]==-10**17: raise ArithmeticError('Bad deletion')
                score+=15*sixterm[h,0]
                full+=sixterm[h,1]
            elif j<112:
                score+=pair[h]
            elif j<147:
                score+=3*filter4[h]
            else:
                t=h&1023
                a=lookup[h&1048575]
                b=lookup[t+(((h>>20)&1023)<<10)]
                if a<0 or b<0: raise ArithmeticError('Invalid probe')
                score+=5*joint[off[t]+a*size[t]+b]+reg[t,h>>30]
        score+=15*15000000000*full
        if full==7: score-=105*106800000000
        result[i]=score
    return result


if __name__=='__main__':
    cover=runpy.run_path(str(here/'coverage.py'),run_name='audit_cases')
    flags=np.concatenate(cover['selected'])
    print('Independent score tables for',len(flags),'tests',flush=True)
    params=(recipes(),six(cover),probes(),cells(),*five(cover))
    small_cases=[0,33117945726,769918,33117945724,20138109536]
    result=scores(np.array(small_cases,dtype=I),*params)
    print('Five reference scores:',result.tolist(),flush=True)
    check(result.tolist()==[-39069450,-60007479,-55582161,-53865126,-4600961686435],'spot comparison')
    vals=scores(flags,*params)
    top=vals.max()
    print('Tests, maximum numerator, number of maximizers:',len(flags),top,np.sum(vals==top))
    print('Maximizing mask:',int(flags[np.argmax(vals)]))
    print('Maximum apart from zero:',vals[flags!=0].max())
    check(len(flags)==4761764 and top==-39069450 and flags[np.argmax(vals)]==0)
    print('PASS. All independent rounded upper scores are negative. Denominator 105000000000000.')
