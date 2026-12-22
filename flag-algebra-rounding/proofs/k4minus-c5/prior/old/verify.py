"""Integer and rational checks. No optimiser or cached hosts required."""
import argparse,filecmp,json,os,re,subprocess,sys,tempfile,time
from fractions import Fraction as R
from itertools import combinations,product
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import weights
ROOT=Path(__file__).resolve().parent
LO=R('.073775')
HI=R('.076923')
TAU=R('.225')
RAD=[248,180,149,131,115,100,85,75,66,60,52,46,40]
GOAL=[300,530,650,710,760,798,836,870,891,918,937,960,1000]
BATCH=['k%02d.cert'%j for j in range(1,len(RAD)+1)]
def check_radius(j):
  prev=R(GOAL[j-1],1000) if j else R(0)
  weights.ball(TAU,prev,R(RAD[j],1000))
def preflight():
 E=weights.E
 for i,j in combinations(range(7),2):
    assert sum(i in e and j in e for e in E)==2
 for m in (4,5):
    for s in combinations(range(7),m):
       g=[e for e in E if set(e)<=set(s)]
       assert len(g)<=2*m-6
       assert len({p for e in g for p in combinations(e,2)})<m*(m-1)//2
       if m==5: assert len(g)==4
 for i in range(7):
    L=[tuple(k for k in e if k!=i)for e in E if i in e]
    ok=any(all(x[a]!=x[b]for a,b in L)for x in product(range(2),repeat=7))
    assert ok and len(L)==6
 assert max(sum(len({x[i]for i in e})==3 for e in E)for x in product(range(3),repeat=7))==6
 assert R(6,7)*(1-7*R('.04'))-R(3,28)-R('.04')/4==R(1,2)
 assert R(9000061,10**15)<R(1,10**8)
 assert R(15**2*8,4*R('.00005'))==9000000
 assert R(24,342)==R(4,57) and R(24*12+1,12*343)<R('.070214')<LO
 assert R('.0735')<LO<HI<R(1,13)
 assert (24+R(1,13))/343<LO<HI and (2+R(4,57))/27>LO
 assert (24+R(4,57))/343==R(4,57) and (2+R(1,13))/27==R(1,13)
 L,H=R(4,57),R(1,13)
 assert H-HI==R(1,13000000) and (24+H)/343==R(313,4459)
 for k in range(1,5):
    gap=(LO-L)/2401**(k-1)-(H-L)/343**k
    assert (gap>0)==(k<=3)
    if k==2:assert R('1.44e-6')<gap<R('1.45e-6')
    if k==3:assert R('4.57e-10')<gap<R('4.58e-10')
 assert R(25063,300000)<R('.08355')
 assert len(BATCH)==len(GOAL) and GOAL[-1]==1000 and RAD[-1]==40
 for j,cert in enumerate(BATCH):
    with (ROOT/cert).open()as f:
       row=list(map(int,f.readline().split()))
       assert row==[22500000,RAD[j]*10**5,GOAL[j]*10**5,25063000,4]
       assert len(f.read().split())==14820+8004*4
 print('Thresholds and template checks passed',flush=True)
def math_checks():
 assert R(25063,300000)<R('.08355') and R(25,343)<R('.0735')<R(2,27)
 assert R('.205')/R('.25063')>R('.817') and R('.19')/R('.25063')>R('.758')
 for a in map(R,['.23','.45']):assert R(3,2)*a*(1-a)**2<R('.205')
 for a in map(R,['.285','.385']):
    assert (1-a**3-(1-a)**3/4)/4-R(109,91)*R(3,2)*a*(1-a)**2+R(18,91)*R('.205')>0
 for x0,x1,k,t in [('.289','.38',R(10733,9267),R('.205')),('.326','.341',R(1013,987),R('.22'))]:
    for w in map(R,[x0,x1]):
       assert (1-w**3-(1-w)**3/4)/4-k*R(3,2)*w*(1-w)**2+(k-1)*t>0
 loss=R(26,987)*(R(2,9)-R('.22'))
 assert loss<R('.00007')*(1-R('.341')**2) and loss<R('.00175')*R('.326')**3
 assert R('.98745')*2+R('15.8')*(R('.2216')-R('.220'))>2
 # The first two applications establish the size and density assumptions
 # needed by the later, more restrictive coloured checks.
 eta=R('.99728')
 assert 2*eta+R('8.56')*R('.00064')>2
 for t,l,h,g,r in [('.220','.329','.338','.25002','.24962'),('.22020','.3305','.336','.25001','.24979')]:
    t,l,h,g,r=map(R,(t,l,h,g,r))
    k=(2-eta)/(eta+R('8.56')*(t-R('.22')))
    for a in (l,h):
       assert (1-a**3-(1-a)**3/4)/4-k*R(3,2)*a*(1-a)**2+(k-1)*t>0
    loss=(k-1)*(R(2,9)-t)
    assert loss<(g-R('.25'))*(1-h*h) and loss<(R('.25')-r)*l**3
 assert R('.90')-R('.006')*R(7)/R('.12')==R('.55')
 for u,t,alpha,w in [('.88','.55','.006','.026'),('.769','.642','.002','.007')]:
    u,t,alpha,w=map(R,[u,t,alpha,w])
    assert u-alpha*49/u<t and 1/w+36/(1-w)>(1-t)/alpha
 assert R('.74')-49*R('.002')==R('.642')
 assert (2-R('1.0028'))/R('1.0028')==R(2493,2507)<1
 assert R(1,18)+R(1,6)*(1-R(1,81))/(1-R(1,2187))==R(4333,19674)
 assert (1-R(1,7**6))/(1-R(1,7**7))==1-R(1,137257)
 print('Rational thresholds passed',flush=True)
def main():
 if not __debug__:raise RuntimeError("Enable assertions")
 parser=argparse.ArgumentParser()
 parser.add_argument('--jobs',type=int,default=min(os.cpu_count()or 1,56))
 parser.add_argument('--only',choices=['sizes','colours','global','cut'])
 args=parser.parse_args()
 assert args.jobs>=1
 os.environ.update(OMP_NUM_THREADS=str(args.jobs),OMP_DYNAMIC='FALSE',OMP_STACKSIZE='16M')
 os.chdir(ROOT);preflight();math_checks()
 start=time.monotonic()
 with tempfile.TemporaryDirectory()as tmp:
    wd=Path(tmp).absolute()
    def run(*cmd):
       print('+',' '.join(map(str,cmd)),flush=True)
       r=subprocess.run(cmd,cwd=wd,text=True,check=True,stdout=subprocess.PIPE)
       print(r.stdout.strip(),flush=True)
       print('%.2fs elapsed'%(time.monotonic()-start),flush=True)
       return r.stdout
    def build(file):
       p=ROOT/file
       out=wd/(p.parent.name+'-'+p.stem)
       c=p.suffix=='.c'
       run('gcc' if c else 'g++','-std=c11' if c else '-std=c++17','-march=native','-O3','-fopenmp','-UNDEBUG',p,'-o',out)
       return out
    def want(key):return args.only in (key,None)
    if want('sizes'):
       with ProcessPoolExecutor(min(13,args.jobs))as pool:list(pool.map(check_radius,range(len(RAD))))
    if want('colours'):
       run(build('linear.cpp'))
       run(build('gram.cpp'))
       assert filecmp.cmp(wd/'flags.txt',ROOT/'flags.txt',shallow=False)
       z=run(build('check.cpp'),*[ROOT/v for v in BATCH])
       q=run(build('audit.cpp'),ROOT/'flags.txt',*[ROOT/v for v in BATCH])
       assert 'active=786137 clean=29447' in q
       maxima=lambda s:re.findall(r'max=(-?\d+)',s)
       assert len(maxima(z))==len(BATCH) and maxima(z)==maxima(q)
       print('All maxima agree',flush=True)
    if want('cut'):
       for src in ('pre','enhance','size'):run(build('cut/'+src+'.cpp'))
       exe=build('cut/exact.cpp')
       for name,mode in [('strength','base'),('tight','tight'),('fine','fine'),('round2','round2'),('round3','round3')]:
           run(exe,ROOT/'cut'/(name+'.cert'),mode)
    if want('global'):
       path=wd/'all8'
       run(build('previous/enumerate.cpp'),path)
       assert path.stat().st_size==5704357*8 and (wd/'all8.raw').stat().st_size==12050826*8
       upper=ROOT/'previous/upper.cert'
       with upper.open()as f:assert list(map(int,f.readline().split()))==[1,25063,100000,10**11,10**11]
       run(build('previous/check.cpp'),upper,path)
 print('PASS',args.only or 'all',flush=True)
if __name__=='__main__':main()
