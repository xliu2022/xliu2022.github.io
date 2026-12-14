"""Rigorous overlap of same-partition seed, continuous root and pair budgets."""
from pathlib import Path
from fractions import Fraction as F
import argparse,subprocess,json,os
from concurrent.futures import ThreadPoolExecutor
from mass import write
from costs import pair,free_cost,mixed,sqrtup
ROOT=Path(__file__).resolve().parents[1]
# At each row use e <= tau - previous_upper_for_s, s <= current_upper_for_s.
# The first two short intervals give better margins near s=0.
BANDS=[(25,51000),(50,52300),(100,49500),(150,46000),(200,44000),(250,43000),(300,45000),(350,47000),(400,49000),(450,51000),(500,52000),(550,54000)]
def local(tmp,threads,tau=550):
    tmp.mkdir(exist_ok=True,parents=True)
    common=[ROOT/'checks/roots.tsv',ROOT/'checks/cubic.tsv']
    subprocess.run(['g++','-std=c++17','-O3','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=signed-integer-overflow',ROOT/'checks/root_cover.cpp','-o',tmp/'root'],check=True)
    assert free_cost()==15 and list(mixed().values())==[15,9,4,1]
    bounds=[];start=0
    for upper,dm in BANDS:
        e=tau-start;s=min(tau,upper);bounds.append((start,e,s,dm));start=s
        if start==tau:break
    assert start==tau
    def one(band):
        low,e,s,dm=band;mass=tmp/f'mass{s}.tsv';write(s,mass)
        data=subprocess.run([tmp/'root',str(e),str(s),str(dm),*common,mass],check=True,capture_output=True,text=True)
        info=json.loads(data.stdout);assert info['unresolved']==0 and info['chambers']==72
        delta=F(dm,10**6);ratio=F(s,10**6)
        assert (F(1,3)-sqrtup(F(28,3)*ratio))/2>delta
        gain=pair(ratio,F(e,10**6),delta)[0];assert gain>0
        info.update(s_lower_ppm=low,pair_gain=str(gain),pair_gain_decimal=float(gain));return info
    with ThreadPoolExecutor(threads) as ex:out=list(ex.map(one,bounds))
    report=dict(tau_ppm=tau,bands=out,nodes=sum(x['nodes'] for x in out),min_gain=min(x['pair_gain_decimal'] for x in out))
    (ROOT/'certificates/local.json').write_text(json.dumps(report,indent=2)+'\n');print('local',tau,report['nodes'],report['min_gain'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tmp',type=Path);p.add_argument('--threads',type=int,default=10);p.add_argument('--tau',type=int,default=550);a=p.parse_args();local(a.tmp,a.threads,a.tau)
