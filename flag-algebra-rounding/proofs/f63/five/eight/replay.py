"""Replay both exact verifiers. Needs only the Python standard library, gzip, g++ and OpenMP."""
from pathlib import Path
import subprocess as sp, sys,os,itertools, tempfile,csv
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
if not __debug__:raise ValueError('assertions must be enabled')
D=Path(__file__).resolve().parent
C=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else D
P=int(os.environ.get('JOBS','4'))
def check(line):
    i,e=line.strip().split('\t')
    edge={tuple(map(int,v)) for v in e.split()}
    assert all(0<=a<b<6 for a,b in edge)
    aut=sum(all(tuple(sorted((p[a],p[b]))) in edge for a,b in edge) for p in itertools.permutations(range(6)))
    mask=sum(1<<(a+b*(b-1)//2) for a,b in edge)
    def run(name,arg):
        with sp.Popen(['gzip','-dc',C/('F'+i+'.txt.gz')],stdout=sp.PIPE) as proc:
            output=sp.check_output([tmp/name,'/dev/stdin',D.parents[1]/'six'/'flag'/'hosts.g6',str(arg)],stdin=proc.stdout,env=dict(os.environ,OMP_NUM_THREADS=os.getenv('PER_JOB','6')))
            assert proc.wait()==0
        return output.decode().splitlines()
    audit=run('audit',e.replace(' ',''))
    values=[];seen=set();census=0
    for row in audit:
        key,a,h,g=map(int,row.split())
        assert key not in seen and 40320%a==0 and a>0
        seen.add(key);census+=40320//a
        assert (720*h)%aut==0
        values.append(g+((720*h//aut)<<86))
    assert len(seen)==12346 and census==1<<28
    lines=run('check',mask)
    assert list(map(int,lines[:-3]))==values
    u=Q(max(values),40320<<86)
    assert Q(int(lines[-3].split()[3]),int(lines[-3].split()[5]))==u
    hi=(u.numerator*10**12//u.denominator)+1
    assert u<Q(hi,10**12)
    row=[i,e,aut,len(values),values.index(max(values)),str(u),'0.%012d'%hi]
    print('PASS',*row,flush=True)
    return row
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as t:
        tmp=Path(t)
        for name in ['audit','check']:
            sp.run([os.environ.get('CXX','g++'),'-std=c++17','-fopenmp','-O3','-march=native',D/(name+'.cpp'),'-o',tmp/name],check=True)
        with ThreadPoolExecutor(P) as pool:
            rows=list(pool.map(check,(D/'targets.tsv').read_text().splitlines()))
        assert len(rows)==1 and Q(rows[0][-1])<Q(".090513")
