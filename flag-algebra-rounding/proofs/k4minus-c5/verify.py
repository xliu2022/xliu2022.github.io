"""Check Theorem 7.5 and Corollary 7.6 without an optimizer."""
import argparse, hashlib, json, os, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as R
from itertools import combinations, permutations
from pathlib import Path

root=Path(__file__).resolve().parent
prior=root/'prior'
if not __debug__: raise RuntimeError("Python assertions must be enabled")
def hashes(directory):
    checks=(directory/'SHA256SUMS').read_text().splitlines()
    for line in checks:
        h,path=line.split('  ',1)
        assert hashlib.sha256((directory/path).read_bytes()).hexdigest()==h,path
    print(len(checks),'matching hashes in',directory,flush=True)

def thresholds():
    t,h,k,l,r,G,P=map(R,('.205','.219','1.1582','.28992','.37960','.25063','.13819'))
    assert [900000*a for a in (G,P,l,r,k,t,h)]==[225567,124371,260928,341640,1042380,184500,197100]
    assert 1< R(10733,9267)<k
    a,b=R('.23'),R('.45')
    assert a<l<R(1,3)<r<b
    assert max(R(3,2)*x*(1-x)**2 for x in (a,b))<t
    assert R(3,4)*(1-a)-6*k*a<0
    assert R(3,16)*(1+b)-R(3,2)*k*(1-b)<0
    def f(x):return (1-x**3-(1-x)**3/4)/4-R(3,2)*k*x*(1-x)**2+(k-1)*t
    assert f(l)>R('4.8e-7') and f(r)>R('9.5e-7')
    D=(k-1)*(R(2,9)-t)
    assert R(1,4)-D/l**3>P
    assert R('.75')-R('.69')>(R('.38')-R(1,3))*(R('2.25')-2*R('.69'))
    print('boundaries',f(l),f(r),'child lower',R(1,4)-D/l**3)
    assert G/3<R('.08355')
    end=R(1,16)
    for name,aux in [('low',None),('reach','p8'),('joint187','t1'),('high',None)]:
        v=json.loads((prior/'global/certs'/(name+'.json')).read_text())
        lo,hi=R(v['a']),R(v['b'])
        assert v['delta']==0 and all(x>=0 for x in v['multipliers'])
        if aux:
            base=list(map(int,(prior/'penalty'/(aux+'.cert')).open().readline().split()))
            start,tau,kappa,V=[R(x,10**6) for x in base]
            assert start<=lo and hi<=R('.077') and tau==R(v['v7']) and kappa==R(v['penalty'])
            assert V*kappa>=R('.225')-tau and R(v['v'])==t
        if name=='high':
            x,y,z,w=[R(i,10**11) for i in v['multipliers']]
            a=R('.0764')
            assert lo>=a and 3*a>G*R('.28') and R(v['v'])==h
            gap=15*(h-t)*(3*a-G*R('.28'))**2/(G*R('.72')**2)-(lo-a)*(x+z*(hi-a))
            print('high Jensen margin using actual coefficients',gap)
            assert gap>R('.000031')
            lo=a
        assert lo<=end<hi
        end=hi
    assert end==R('.08355')
    print('PASS overlap, positivity and rational constants')

def templates():
    for r,code in [(3,'123'),(7,'124 137 156 235 267 346 457 126 134 157 237 245 356 467')]:
        edges={frozenset(map(int,w)) for w in code.split()}
        V=set(range(1,r+1))
        assert 24*len(edges)==r**3-r and all(len(f)==3 and f<=V for f in edges)
        for m in (4,5):
            for S in combinations(V,m): assert sum(f<=set(S) for f in edges)<=2*m-6
        for pair in combinations(V,2):
            A=set(pair)
            assert sum(A<=f for f in edges)==(1 if r==3 else 2)
            while True:
                more=A.union(*(f for f in edges if len(A&f)>=2))
                if A==more:break
                A=more
            assert A==V
    assert (24+R(1,12))/343<R('.0735')<(2+R(1,16))/27
    print('PASS both templates, all 24 pair closures, q split')

def compare(first,second):
    # Map the output representing an orbit in arbitrary colours to the
    # least hypergraph in sorted colours. This also checks multiplicities.
    actions={}
    bits=sorted(combinations(range(6),3),key=lambda z:z[::-1])
    val={z:1<<i for i,z in enumerate(bits)}
    for p in permutations(range(6)):
        actions[p]=[val[tuple(sorted(p.index(i) for i in z))] for z in bits]
    expected={}
    for line in second.read_text().splitlines():
        g,w,n=map(int,line.split())
        assert (g,w) not in expected and n<0
        expected[g,w]=n
    assert len(expected)==6062
    renames={}
    for line in first.read_text().splitlines():
        g,c,n=map(int,line.split())
        if c not in renames:
            labels=[(c//3**i)%3 for i in range(6)]
            sizes=sorted([labels.count(i) for i in range(3)],reverse=True)
            w=100*sizes[0]+10*sizes[1]+sizes[2]
            group=[]
            for p,values in actions.items():
                parts=[{labels[i] for i in p[sum(sizes[:k]):sum(sizes[:k+1])]} for k in range(3)]
                if all(len(s)<=1 for s in parts):group.append(values)
            assert group
            renames[c]=w,group
        w,group=renames[c]
        indices=[i for i in range(20) if g>>i&1]
        z=min(sum(a[i] for i in indices) for a in group)
        assert expected.pop((z,w))==n
    assert not expected
    print('PASS all 6062 signed integer numerators agree by coloured isomorphism class',flush=True)

def local():
    with tempfile.TemporaryDirectory() as wd:
        wd=Path(wd)
        for name in ('exact','audit'):
            subprocess.run(['g++','-std=c++17','-O3','-UNDEBUG','-fsanitize=undefined','-fno-sanitize-recover=all',
                            root/(name+'.cpp'),'-o',wd/name],check=True,cwd=wd)
            subprocess.run([wd/name,root/'six.cert',wd/(name+'.tsv')],check=True,cwd=wd)
        compare(wd/'exact.tsv',wd/'audit.tsv')

def earlier(jobs):
    # These independent groups each use a fresh directory. Limit the number
    # of OpenMP workers for the two large eight-vertex programs.
    parallel=jobs>=12
    workers=str(max(1,(jobs-1)//3) if parallel else jobs)
    groups=[
     ('seven and coarse upper',['old/verify.py','--jobs',workers]),
     ('eight and both roots',['verify.py','--only','eight','--jobs',workers]),
     ('coloured three-cut',['three/verify.py','--old',str(prior/'old')]),
     ('seven-colour penalty',['penalty/run.py','--threads',workers,'p8.cert','t1.cert']),
     ('mixed spectrum',['spectrum/verify.py'])]
    def run(item):
        label,args=item
        print('BEGIN',label,flush=True)
        r=subprocess.run([sys.executable,'-B',*args],cwd=prior,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print('OUTPUT',label,'\n'+r.stdout,flush=True)
        r.check_returncode()
        assert 'PASS' in r.stdout
    with ThreadPoolExecutor(max_workers=4 if parallel else 1) as pool:list(pool.map(run,groups))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=min(48,os.cpu_count() or 1))
    parser.add_argument('--only',choices=['local','prior','all'],default='all')
    args=parser.parse_args()
    assert args.jobs>=1
    start=time.monotonic()
    if (root/'SHA256SUMS').exists():hashes(root)
    thresholds();templates()
    if args.only!='prior':local()
    if args.only!='local':earlier(args.jobs)
    print('PASS',args.only,'elapsed %.2fs'%(time.monotonic()-start))
