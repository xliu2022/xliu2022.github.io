"""Cold, exact replay of the F26 local refinement and global interval."""
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile,time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
from math import ceil,prod
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent;LOC=ROOT/'local';C=ROOT/'certificates'
sys.path[:0]=[str(LOC),str(ROOT/'seed')]
from root_polynomials import upper_sqrt
from joint import root_margins
from report import checks
from template import good,graph_id,E as edges
from mass_bounds import sqrt_up
from mixed_bounds import main as mixed
from typed_first import typed
from free_bounds import compute as root_pair
from disjoint_bounds import disjoint
from star import classes,matrix_of,nonsingular_subsets
from refined_roots import write as root_file
from shared_internal import solve as shared_file
def obj(p):return json.loads(Path(p).read_text())
def canonical(o):return json.loads(json.dumps(o))
def short_run(cmd,env):
    return subprocess.run([str(v) for v in cmd],check=True,stdout=subprocess.PIPE,env=env,cwd=ROOT).stdout
def polynomial_spots(path,prefix):
    import random,struct
    rng=random.Random(260413);data=[]
    for row in Path(path).read_text().splitlines():
        a=list(map(int,row.split()));s=[i for i,x in enumerate(a[:10]) for _ in range(x)];data.append((s,a[-2:]))
    for d in range(1,6):
        with open(str(prefix)+str(d),'rb') as f:
            for _ in range(5):
                v=[rng.randrange(d+1) for i in range(10)];s=[0,0];idx=0
                for x in v:idx=idx*(d+1)+x
                for mon,c in data:
                    w=d**(5-len(mon))*prod(v[i] for i in mon);s[0]+=w*c[0];s[1]+=w*c[1]
                f.seek(16*idx);assert struct.unpack('=qq',f.read(16))==tuple(s)
def run(args):
 if not __debug__:raise RuntimeError('Python assertions are required')
 with tempfile.TemporaryDirectory(prefix='f26-replay-',dir=args.temp) as tmp:
    tmp=Path(tmp);env=dict(os.environ,OMP_NUM_THREADS=str(args.threads),OPENBLAS_NUM_THREADS='1');env.pop('PETERSEN_TABLE_CACHE',None)
    py=sys.executable
    def cc(name,src,omp=False):
        exe=tmp/name;short_run(['g++','-O3','-std=c++17',*(['-fopenmp'] if omp else []),ROOT/src,'-o',exe],env);return exe
    def equal(k,v):assert canonical(v)==obj(C/(k+'.json')),k
    def local():
        m=tmp/'markers';raw=short_run([py,LOC/'census.py',m],env);equal('census',json.loads(raw));assert m.read_bytes()==(ROOT/'source/markers.txt').read_bytes()
        sets=good(26);assert sets==[tuple(map(int,s.split())) for s in (LOC/'F26-sets.txt').read_text().splitlines()]
        F=next(iter(graph_id(edges[26])))
        for size in range(2,6):
            for M in combinations(range(6),size):
                assert any(len({(F>>(max(i,j)*(max(i,j)-1)//2+min(i,j)))&1 for j in M})==2 for i in set(range(6))-set(M))
        assert json.loads(short_run([cc('place','local/placements.cpp')],env))==obj(C/'placements.json')
        short_run([cc('ind','local/independent.cpp'),26,LOC/'F26'],env)
        for name,src,file in [('mixed','mixed_profiles','mixed'),('free','free_pair','free'),('disjoint','disjoint','disjoint'),('fork','fork','fork'),('conditional','conditional_free','conditional')]:
            t=tmp/(name+'.tsv');short_run([cc(name,'local/'+src+'.cpp'),t],env);assert t.read_bytes()==(LOC/f'F26-{file}.tsv').read_bytes()
        short_run([cc('diff','local/check_mixed.cpp'),LOC/'F26-mixed.tsv'],env)
        short_run([py,LOC/'check_mass.py'],env)
        from deficit import compute
        equal('deficit',compute())
        ppm=[0,10,16,30,50,75,100,200,300,647]
        equal('mixed',mixed(ppm,1));equal('typed',typed(ppm));equal('free',root_pair(ppm,2));equal('fork',root_pair(ppm,3));equal('disjoint',disjoint(ppm))
        from conditional_caps import build
        equal('conditional-free',{m:build(m) for m in ppm})
        cs=classes(ppm);stars=obj(C/'star.json')
        for m in ppm:
            v=stars[str(m)];assert cs[m]==v['cells']
            mat,t=matrix_of(cs[m]);ok,n=nonsingular_subsets(mat,t,Q(v['a']),Q(v['c']),True);assert ok and n==v['orbit_supports']
        print('PASS integer placements, independent finite differences, 578 Bernstein controls, curvature, and 73 star supports per budget',flush=True)
    def previous():
        fol=ROOT/'source/previous'
        p=tmp/'previous.json'
        short_run([py,ROOT/'seed/second.py','--threads',args.threads,'--out',p,'--joint',C/'joint-weights.json',*[fol/f for f in ('seed26','density26','seed47')]],env)
        results=obj(p);equal('joint-hosts',results.pop('joint_joint-weights'));equal('previous-check',results)
        fresh=tmp/'markers.tsv'
        short_run([cc('marker','seed/markers.cpp',True),ROOT/'source/markers.txt',ROOT/'source/hosts.g6',fresh],env)
        assert (ROOT/'seed/markers.tsv').read_bytes()==fresh.read_bytes()
        assert Q(obj(fol/'seed26/verified.json')['seed'])<Q(647,10**6)
        print('PASS 12,346 hosts, initial partition and joint bound',flush=True)
    def profile():
        o=obj(C/'neighborhood.json');equal('outcome',checks(o));assert o['total_ppm']==150
        grid=cc('grid','local/root_grid.cpp',True);cover=cc('cover','local/refined_cover.cpp',True);d=tmp/'lattices';d.mkdir()
        shared_file(d);masses=sorted({z.get('root_m',v['m']) for v in o['bands'] for z in v['roots']})
        for m in masses:root_file(d,m)
        names=[f'd{j}' for j in range(6)]+['j0b1','j1b1','j7b1']+[f'root{m}' for m in masses]
        assert (d/'j0b1.tsv').read_bytes()==(d/'u0b1.tsv').read_bytes()
        assert all(not p.stat().st_size for p in list(d.glob('*b0.tsv'))+list(d.glob('*b2.tsv')))
        def make(name):
            src=d/(name+'.tsv');prefix=d/(name+'-')
            short_run([grid,src,prefix],dict(env,OMP_NUM_THREADS=str(max(1,args.threads//4))));polynomial_spots(src,prefix)
        with ThreadPoolExecutor(4) as pool:list(pool.map(make,names))
        def check_band(v):
            for z in v['roots']:
                m=z.get('root_m',v['m']);r=upper_sqrt(Q(m,10**6));rem=ceil(10**6*((1+10*r)**5-1-50*r));floor=max(0,int(10**6*(1-10*r)**5))
                out=json.loads(short_run([cover,d/f'root{m}-',v['e'],ceil(10**6*r),z['delta'],0,30240,z['budget'],d/'d',m,rem,z['U_ppm'],z['J_ppm'],floor,z.get('split',0)],dict(env,OMP_NUM_THREADS=str(max(1,args.threads//args.parallel)))))
                assert out['unresolved']==0 and out['range']==[0,30240],out
            print('PASS root budget',v['e'],v['m'],'max degree',v['roots'][-1]['delta'],flush=True)
        with ThreadPoolExecutor(args.parallel) as pool:list(pool.map(check_band,o['bands']))
    t=time.monotonic()
    if args.only in ('all','local'):local()
    if args.only in ('all','previous'):previous()
    if args.only in ('all','profile'):profile()
    print('PASS',args.only,'elapsed seconds',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--only',choices=('local','previous','profile','all'),default='all');p.add_argument('--threads',type=int,default=24);p.add_argument('--parallel',type=int,default=3);p.add_argument('--temp',type=Path);run(p.parse_args())
