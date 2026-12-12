import sys, json, itertools, time, gzip, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.sparse import csc_matrix,hstack,save_npz,load_npz
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'deps'))
import cvxpy as cp
OLD=HERE.parent/'certificate_analysis'
sys.path.insert(0,str(OLD))
import sparse_search as old
from verify import positions,Projection,relabellings
c=old.c

def root1():
    target=HERE/'root1.npz'
    if target.exists():
        z=np.load(target)
        return z['M'],z['basis'],z['flags']
    # Enumerate all mixed 3-point structures; root0 fixed.
    flags=set()
    for g in range(8):
        for h in range(1+(g==7)):
            code=g|(h<<3)
            flags.add(min(p(code) for p in relabellings(3,1)))
    flags=sorted(flags)
    mp={}
    for i,g in enumerate(flags):
        for p in relabellings(3,1):mp[p(g)]=i
    d=len(flags)
    rows=[]
    for r in range(7):
        row=[0]*d
        for u,v in itertools.product(range(7),repeat=2):
            row[mp[old.fano_code((r,u,v))]]+=old.weights[u]*old.weights[v]
        rows.append(row)
    V=sp.Matrix(rows)
    basis=np.array([old.primitive(v) for v in V.nullspace()],dtype=float).T
    M=np.zeros((804,d*(d+1)//2))
    lproj=Projection(6,(0,1,2));rproj=Projection(6,(0,3,4))
    for hi,host in enumerate(c['hosts']):
        orbit={p(host) for p in relabellings(6)}
        for code in orbit:
            i,j=sorted((mp[lproj(code)],mp[rproj(code)]))
            M[hi,i*d-i*(i-1)//2+(j-i)]+=1/len(orbit)
    print('root1',flags,'kernel',basis.shape,flush=True)
    np.savez(target,M=M,basis=basis,flags=np.array(flags))
    return M,basis,np.array(flags)

def root3(root):
    target=HERE/f'root3_{root}.npz'
    if target.exists():
        z=np.load(target)
        return z['M'],z['basis'],z['flags']
    flags=set()
    proj=Projection(4,(0,1,2))
    for host,_ in c['shadow']:
        for perm in relabellings(4):
            code=perm(host)
            if proj(code)==root:flags.add(code)
    flags=sorted(flags);mp={g:i for i,g in enumerate(flags)}
    d=len(flags);rows=set()
    for fixed in itertools.product(range(7),repeat=3):
        if old.fano_code(fixed)!=root:continue
        row=[0]*d
        for u in range(7):
            row[mp[old.fano_code(fixed+(u,))]]+=old.weights[u]
        rows.add(tuple(row))
    V=sp.Matrix(sorted(rows)) if rows else sp.zeros(0,d)
    basis=np.array([old.primitive(v) for v in V.nullspace()],dtype=float).T
    M=np.zeros((804,d*(d+1)//2))
    lproj=Projection(6,(0,1,2,3));rproj=Projection(6,(0,1,2,4))
    for hi,host in enumerate(c['hosts']):
        orbit={p(host) for p in relabellings(6)}
        for code in orbit:
            l,r=lproj(code),rproj(code)
            if l not in mp:continue
            i,j=sorted((mp[l],mp[r]))
            M[hi,i*d-i*(i-1)//2+(j-i)]+=1/len(orbit)
    print('root3',root,'flags',d,'kernel',basis.shape,flush=True)
    np.savez(target,M=M,basis=basis,flags=np.array(flags))
    return M,basis,np.array(flags)

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--blocks',default='0,1')
    p.add_argument('--root1',action='store_true')
    p.add_argument('--root3',default='')
    p.add_argument('--fixed-old',action='store_true')
    p.add_argument('--trace',action='store_true')
    p.add_argument('--interior',action='store_true')
    p.add_argument('--good-pairs',action='store_true')
    p.add_argument('--out',default='r1r2')
    args=p.parse_args()
    M,sh,ed,bvec,offsets,bases=old.load()
    block_ids=[int(x) for x in args.blocks.split(',') if x]
    expr=0;vars=[];exprs=[];counts=[];labels=[];boundcon=[];reg=0
    def add(label,A,B):
        nonlocal expr,reg
        P=np.linalg.qr(B)[0]
        k=P.shape[1]; d=P.shape[0]
        R=cp.Variable((k,k),symmetric=True)
        Q=P@R@P.T
        tri=np.triu_indices(d)
        vv=cp.hstack([Q[i,j] for i,j in zip(*tri)])
        expr=expr+A@vv
        boundcon.append(R >> (1e-5*np.eye(k) if args.interior else 0))
        reg=reg+cp.trace(R)
        vars.append(R);exprs.append(Q);labels.append(label)
    if args.root1:
        A,B,flags=root1();add(-1,A,B)
    for root in [int(x) for x in args.root3.split(',') if x]:
        A,B,flags=root3(root);add(-100-root,A,B)
    for bi in block_ids:
        d=len(c['blocks'][bi]['flags'])
        B=np.array(bases[bi],float).T
        if args.good_pairs and bi in [0,1]:
            good={0:{0,10,22,23,26},1:{4,5,21,22,23,24,30,31,32,33,34,35,36}}[bi]
            B=B[:,[j for j in range(B.shape[1]) if set(np.flatnonzero(B[:,j]))<=good]]
        A=M[:,offsets[bi]:offsets[bi]+d*(d+1)//2]
        add(bi,A,B)
    if args.fixed_old:
        for bi in range(2,18):
            d=len(c['blocks'][bi]['flags'])
            from fractions import Fraction
            v=np.array([float(Fraction(x)) for x in c['blocks'][bi]['gram']])
            lam=cp.Variable(nonneg=True)
            expr=expr+np.asarray(M[:,offsets[bi]:offsets[bi]+len(v)]@v).ravel()*lam
            vars.append(lam);exprs.append(lam);labels.append(100+bi)
            reg=reg+lam
    a=cp.Variable(16);b=cp.Variable(5,nonneg=True);gap=cp.Variable()
    if args.interior:
        import csv
        with open(old.SRC/'tight-six.csv') as f:
            good=np.array([int(r['host_index']) for r in csv.DictReader(f)])
        bad=np.array([i for i in range(804) if i not in good])
        coef=expr+sh@a+ed@b-bvec
        cons=boundcon+[gap==0,coef[good]==0,coef[bad]<=-1e-7]
        objective=reg
    else:
        cons=boundcon+[expr+sh@a+ed@b<=bvec+gap]
    if args.trace and not args.interior:
        cons+=[gap<=1e-9]
        objective=reg
    elif not args.interior:objective=gap
    prob=cp.Problem(cp.Minimize(objective),cons)
    print('Solving',args.out,'blocks',labels,'scalar vars',prob.size_metrics.num_scalar_variables,flush=True)
    t=time.monotonic()
    try:
        ans=prob.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_feas=1e-9,tol_gap_rel=1e-9,max_iter=150,verbose=False)
    except Exception as e:
        print('SOLVER ERROR',repr(e),flush=True)
        return
    print('result',prob.status,'gap',gap.value,'objective',ans,'time',time.monotonic()-t,flush=True)
    if gap.value is None:return
    qs=[np.asarray(Q.value).tolist() for Q in exprs]
    data={'status':prob.status,'gap':float(gap.value),'upper':.12+float(gap.value),'labels':labels,'Q':qs,'a':a.value.tolist(),'b':b.value.tolist(),'max_excess':float(np.max(expr.value+sh@a.value+ed@b.value-bvec-gap.value))}
    (HERE/(args.out+'.json')).write_text(json.dumps(data))
    print('max_excess',data['max_excess'],'b',b.value,flush=True)
    for label,Q in zip(labels,exprs):
        z=np.asarray(Q.value)
        if z.ndim==2:
            ev=np.linalg.eigvalsh(z)
            print('block',label,'trace',np.trace(z),'rank',sum(ev>1e-6),'min',ev[0],flush=True)
        else:print('block',label,'scale',z,flush=True)

if __name__=='__main__':main()
