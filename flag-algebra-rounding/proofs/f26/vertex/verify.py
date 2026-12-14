"""Exact replay of the vertex-rigidity calculation using a temporary directory."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import argparse,json,os,subprocess,sys,time
from direct_data import HERE,SCHEDULE,prepare
from root_enumeration import rebuild
from check_endgame import check
from replay_cover import replay,load_record
from uniform import run as uniform
from class_sizes import run as sizes
from chains import build as make_cubics
from check_chains import run as check_cubics
from check_caps import check as caps

def same(path,data):
    assert json.loads((HERE/path).read_text())==json.loads(json.dumps(data)),path

def cpp(src,exe):
    subprocess.run(['g++','-O3','-std=c++17',HERE/src,'-o',exe],check=True)

def records():
    # This cross-check is separate from the arithmetic replay of the cover.
    report=json.loads((HERE/'status.json').read_text())
    endgame=json.loads((HERE/'endgame.json').read_text())
    assert report['complete'] and len(SCHEDULE)==len(report['bands'])==9
    assert [[a,b,d] for a,b,e,d in SCHEDULE]==endgame['bands']
    prev=0
    for (lo,m,e,d),row in zip(SCHEDULE,report['bands']):
        assert lo==prev and lo<m and e+lo==647
        assert [lo,m,e,d]==[row[k] for k in ('low','high','error','degree')]
        prev=m
        path,groups,uncovered=load_record(m,e,d)
        assert not uncovered and sorted(i for _,_,ids in groups for i in ids)==list(range(30240))
        saved=json.loads((HERE/'independent-cover'/f'{m}.json').read_text())
        assert saved['first_proof']==path.name and saved['band']==[lo,m,e,d]
        assert [a[:3] for a in saved['direct_passes']]==[[u,v,len(ids)] for u,v,ids in groups]
        assert saved['chambers']==row['first']==row['direct']==30240
        assert sum(a[3] for a in saved['direct_passes'])==row['direct_nodes']
    assert prev==385 and report['direct_total']==report['first_total']==272160
    print('PASS index of 272160 chambers in both sets of coverage records',flush=True)

def finite(tmp):
    records()
    report,poly=rebuild();same('enumeration.json',report);same('root-polynomial.json',poly)
    print('PASS 1024 binary signatures and every coefficient of the rooted power bound',flush=True)
    cpp('../local/profiles.cpp',tmp/'ideal')
    subprocess.run([tmp/'ideal','26',tmp/'fresh'],check=True)
    for stem in ('root','pair','sensitivity'):
        assert (tmp/f'fresh-{stem}.tsv').read_bytes()==(HERE.parent/f'local/F26-{stem}.tsv').read_bytes()
    print('PASS all ten signed repair payoffs from ordered five-tail configurations',flush=True)
    cpp('charge.cpp',tmp/'charge');cpp('check_charges.cpp',tmp/'check_charges')
    subprocess.run([tmp/'charge',tmp/'charges.tsv'],check=True)
    assert (tmp/'charges.tsv').read_bytes()==(HERE/'charges.tsv').read_bytes()
    subprocess.run([tmp/'check_charges',tmp/'charges.tsv'],check=True)
    cpp('check_simplex.cpp',tmp/'check_simplex')
    subprocess.run([tmp/'check_simplex'],check=True)
    caps()
    same('uniform.json',uniform());same('class-sizes.json',sizes());same('endgame.json',check())
    subprocess.run([sys.executable,HERE/'check_boxes.py'],check=True)
    print('PASS class-size bounds, continuous diagonal and final detector inequalities',flush=True)

def full(tmp,a):
    cubics=tmp/'cubics';direct=tmp/'direct-data'
    bands=[r[1] for r in SCHEDULE]
    make_cubics(bands,cubics);check_cubics(cubics,bands)
    prepare(direct,a.threads)
    if (HERE/'direct-hashes.json').exists():
        assert json.loads((HERE/'direct-hashes.json').read_text())==json.loads((direct/'hashes.json').read_text())
    p=min(a.parallel,a.threads)
    opt=SimpleNamespace(chains=cubics,direct=direct,out=tmp/'coverage',wait=False,threads=max(1,a.threads//p))
    with ThreadPoolExecutor(p) as pool:list(pool.map(lambda j:replay(j,opt),SCHEDULE))
    print('PASS all nine full ten-dimensional domains, 272160 ordered chambers',flush=True)

def previous(a):
    root=HERE.parent
    for part in ('local','previous','profile'):
        subprocess.run([sys.executable,root/'verify.py','--only',part,'--threads',str(a.threads),
                        '--parallel',str(min(a.threads,a.parallel))],check=True,cwd=root)
    subprocess.run([sys.executable,root/'forbidden/verify.py','--threads',str(a.threads)],check=True,cwd=root)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Python assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--only',choices=('all','finite','cover'),default='all')
    p.add_argument('--threads',type=int,default=48);p.add_argument('--parallel',type=int,default=4)
    p.add_argument('--scratch',type=Path);p.add_argument('--prior',action='store_true')
    a=p.parse_args();assert a.threads>=1 and a.parallel>=1
    start=time.monotonic()
    with TemporaryDirectory(dir=a.scratch) as work:
        tmp=Path(work)
        if a.only!='cover':finite(tmp)
        if a.only!='finite':full(tmp,a)
        if a.prior:previous(a)
    print('PASS',a.only,'elapsed seconds',round(time.monotonic()-start,2),flush=True)
