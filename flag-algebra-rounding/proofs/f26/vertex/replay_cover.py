"""Replay accepted simplices with the independently polarized fifth-degree tables."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from math import ceil,comb
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,json,os,subprocess,time
from direct_data import HERE,SCHEDULE
from caps import upper_sqrt

def load_record(m,e,d):
    if m in (50,75,100):
        suffix='' if m==50 else '-box'
        path=HERE/f'search-{m}-{e}-{d}-0-30240-1-25000--4{suffix}.json'
        if not path.exists():return
        passes=[json.loads(path.read_text())]
    else:
        path=HERE/'bands'/f'{m}-{e}-{d}.json'
        if not path.exists():return
        v=json.loads(path.read_text());assert (m,e,d)==(v['mass'],v['error'],v['deviation'])
        passes=v['passes']
    initial=list(range(30240));groups=[]
    for step in passes:
        assert [step[k] for k in ('mass_ppm','error_ppm','deviation_ppm')]==[m,e,d]
        assert step['range']==[0,30240] and step['stride']==1
        remain=step['unresolved'];assert remain==sorted(set(remain)) and set(remain)<=set(initial)
        assert len(remain)==step['counts'][0] and sum(step['counts'])==len(initial)
        good=sorted(set(initial)-set(remain))
        if good:groups.append((step['split'],step['budget'],good))
        initial=remain
    return path,groups,initial


def replay(job,a):
    _,m,e,d=job
    start=time.monotonic()
    while True:
        record=load_record(m,e,d)
        if record and not record[2]:break
        if not a.wait:raise RuntimeError(f'coverage incomplete for {m} ppm')
        time.sleep(12)
    src,groups,_=record;rad=upper_sqrt(F(m,10**6));s=F(m,10**6)
    sh=1-10*upper_sqrt(F(9,2)*s)-100*s-sum(comb(5,j)*upper_sqrt(40*s)**j for j in (3,4,5))
    floor=int(10**6*max((1-10*rad)**5,sh))
    env=dict(os.environ,OMP_NUM_THREADS=str(a.threads))
    if m!=50:
        box=json.loads((HERE/f'rem{m}e{e}.json').read_text())
        neg,pos=box['negative_ppm'],box['positive_ppm']
        floor=max(floor,int(10**6*(1-F(neg,10**5))**5))
        env.update(F26_VERTEX_REMAINDER=str(a.direct/f'rem{m}e{e}-'),F26_NEG_PPM=str(neg),F26_POS_PPM=str(pos))
    results=[]
    with TemporaryDirectory() as td:
        ids=Path(td)/'chambers';env['F26_VERTEX_INDICES']=str(ids)
        for depth,budget,selected in groups:
            ids.write_text(''.join(f'{i}\n' for i in selected))
            cmd=[a.direct/'cover',a.direct,a.chains/f'charge{m}.bin',m,e,d,ceil(rad*10**6),
                 ceil(10**6*((1+10*rad)**5-1-50*rad)),floor,0,30240,budget,depth,1]
            r=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env)
            if r.returncode:raise RuntimeError((cmd,r.returncode,r.stderr,r.stdout[:900]))
            v=json.loads(r.stdout)
            assert v['counts'][0]==0 and sum(v['counts'])==len(selected) and not v['unresolved']
            results.append([depth,budget,len(selected),v['nodes']])
            print('PASS',m,'ppm, depth',-depth,'chambers',len(selected),flush=True)
    assert sum(r[2] for r in results)==30240
    data=dict(first_proof=src.name,band=list(job),direct_passes=results,chambers=30240)
    a.out.mkdir(exist_ok=True,parents=True)
    (a.out/f'{m}.json').write_text(json.dumps(data,indent=2)+'\n')
    print('PASS direct full band',m,'ppm, elapsed',round(time.monotonic()-start,1),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--direct',type=Path,required=True);p.add_argument('--chains',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int,default=12)
    p.add_argument('--parallel',type=int,default=4);p.add_argument('--wait',action='store_true')
    p.add_argument('masses',nargs='*',type=int);a=p.parse_args()
    jobs=[r for r in SCHEDULE if not a.masses or r[1] in a.masses]
    with ThreadPoolExecutor(a.parallel) as ex:list(ex.map(lambda r:replay(r,a),jobs))
