"""Independent verifier driver. No Sage, solver or primary verification code."""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip,json,numpy as np,subprocess,os,hashlib
ROOT=Path(__file__).resolve().parent
def export(tmp,case):
    part=ROOT/case
    m=json.loads((part/'certificate.json').read_text())
    cert=np.load(part/'factors.npz',allow_pickle=False)
    blocks=json.loads(gzip.decompress((ROOT/'all_flags.json.gz').read_bytes()))
    with (tmp/case).open('wb') as f:
        def emit(*args):f.write((' '.join(map(str,args))+'\n').encode())
        emit(len(m['indices']),m['factor_bits'],m['scale'],m['correction_denominator'])
        for pos,k in enumerate(m['indices']):
            i=pos if case=='five' else k
            b=blocks[k];l=cert['L'+str(i)];n=b['n'];d=l.shape[0]
            assert l.shape==(d,d)
            emit(b['t'],b['root'],n,d,m['reserves'][i]);emit(*b['flag'])
            p=cert[('E' if case=='five' else 'P')+str(i)]
            q=cert['Q'+str(i)] if case=='six' else np.zeros_like(p)
            assert p.shape==q.shape==(n,d)
            for z in [p,q,l]:
                assert z.dtype.kind=='i'
                z.tofile(f,sep=' ');emit()
            fixes=[c for c in m['corrections'] if c[0]==i]
            emit(len(fixes))
            for c in fixes:emit(*c[1:],*([0] if case=='five' else []))
        emit(len(m['extra']))
        for x in m['extra']:
            if case=='five':emit(x,0)
            else:emit(*x)
        f.write((part/'spec.txt').read_bytes())
def check(tmp):
    cmd=['g++','-O3','-std=c++17','-fopenmp',str(ROOT/'repeat.cpp'),'-o',str(tmp/'check')]
    cmd.append('-lgmp')
    subprocess.run(cmd,check=True)
    for case in ('five','six'):export(tmp,case)
    subprocess.run([tmp/'check',ROOT/'hosts.g6',tmp/'five',tmp/'six',tmp/'first',tmp/'second'],check=True)
    assert (tmp/'first').read_bytes()==gzip.decompress((ROOT/'five/slacks.txt.gz').read_bytes())
    digest=hashlib.sha256((tmp/'second').read_bytes()).hexdigest()
    rows=(tmp/'second').read_bytes().splitlines()
    assert [g for g,a,b in map(bytes.split,rows) if a==b==b'0']==(ROOT/'six/tight.g6').read_bytes().splitlines()
    print('Secondary SHA256:',digest)
    assert digest==(ROOT/'six/rows.sha256').read_text().strip()
    print('Both independent row reconstructions agree.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    with TemporaryDirectory() as d:check(Path(d))
