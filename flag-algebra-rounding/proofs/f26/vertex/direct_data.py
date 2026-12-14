"""Independent, exact preparation from the archived rooted integer coefficients."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from hashlib import sha256
import argparse,json,os,subprocess,sys
from mass_boxes import HERE,build as mass_box
sys.path.insert(0,str(HERE.parent/'local'))
from shared_internal import solve
from refined_roots import write

SCHEDULE=[(0,50,647,177000),(50,75,597,179000),(75,100,572,179000),
          (100,150,547,176000),(150,200,497,173000),(200,250,447,169000),
          (250,300,397,166500),(300,350,347,163500),(350,385,297,161500)]

def prepare(out,threads):
    out.mkdir(exist_ok=True,parents=True)
    base=(HERE.parent/'local/refined_cover.cpp').read_text()
    i=base.index('vector<Z> values(');j=base.index('vector<Z> polar(',i)
    alternative=r'''vector<Z> values(const V&order,const int* map,int ch,vector<Grid>*family){
        int step[10],prefix[11]={};step[9]=1;
        for(int i=8;i>=0;i--)step[i]=6*step[i+1];
        for(int i=0;i<10;i++)prefix[i+1]=prefix[i]+step[map?map[order[i]]:order[i]];
        if(family[5].size()!=60466176)throw runtime_error("bad direct polarization table");
        vector<Z> vals;vals.reserve(mon[5].size());
        for(auto m:mon[5]){
            int at=0;for(int k:m)at+=prefix[k];
            vals.push_back(family[5][at][ch]);
        }
        return vals;
    }
    '''
    hdr=out/'direct_base.h';hdr.write_text(base[:i]+alternative+base[j:])
    def cc(src,exe,flags=()):
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=signed-integer-overflow',*flags,HERE/src,'-o',out/exe],check=True)
    cc('direct.cpp','direct')
    cc('vertex_cover.cpp','cover',(f'-DF26_DIRECT_BASE="{hdr.resolve()}"',))
    solve(out);assert (out/'j0b1.tsv').read_bytes()==(out/'u0b1.tsv').read_bytes()
    names=[f'd{k}' for k in range(6)]+['j0b1','j1b1','j7b1']
    for lo,m,e,d in SCHEDULE:
        write(out,m);names.append(f'root{m}')
        if m!=50:
            opt=SimpleNamespace(out=out,bin=None,threads=1,steps=14,records=out)
            mass_box(f'{m},{e}',opt);name=f'rem{m}e{e}';names.append(name)
            assert json.loads((out/(name+'.json')).read_text())==json.loads((HERE/(name+'.json')).read_text())
    def once(n):
        path=out/(n+'.polar')
        subprocess.run([out/'direct',out/(n+'.tsv'),path],check=True,
                       env=dict(os.environ,OMP_NUM_THREADS=str(max(1,threads//4))))
        assert path.stat().st_size==16*6**10
        with path.open('rb') as fp:
            h=sha256()
            while block:=fp.read(4<<20):h.update(block)
        return n,h.hexdigest()
    with ThreadPoolExecutor(min(4,threads)) as ex:hashes=dict(ex.map(once,names))
    (out/'hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
    print('PASS direct fifth-degree polarizations for',len(hashes),'pairs of coefficient tables',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--threads',type=int,default=20)
    a=p.parse_args();prepare(a.out.resolve(),a.threads)
