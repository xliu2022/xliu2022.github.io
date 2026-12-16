"""Independent integer replay using the raw ordered indicators in audit.cpp."""
from fractions import Fraction as Q
import gzip, json, os, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parent
five=root.parent/'p3isolates'
certs=[np.load(root/(s+'.npz'),allow_pickle=False) for s in ['seed','joint0','joint85','joint135']]
def replay(tmp):
    tab=tmp/'input'
    with tab.open('w') as fp:
        blocks=json.loads(gzip.decompress((root/'all_flags.json.gz').read_bytes()))
        print(len(blocks),file=fp)
        for k,b in enumerate(blocks):
            print(b['t'],b['root'],b['n'],*b['flag'],file=fp)
            for z in certs:
                key=f'F{k}'
                if key not in z:print(0,file=fp);continue
                ar=z[key]
                assert ar.dtype.kind=='i' and ar.shape[0]==b['n']
                print(ar.shape[1],file=fp)
                np.savetxt(fp,ar,fmt='%d')
    exe=tmp/'direct'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',root/'audit.cpp','-o',exe],check=True)
    result=subprocess.check_output([exe,tab,root/'h7.g6',five/'hosts.g6'],env=dict(os.environ,OMP_NUM_THREADS=sys.argv[1] if len(sys.argv)>1 else '24'))
    return [list(map(int,line.split())) for line in result.splitlines()]
def verify(rows):
    small={k[0]:i for i,k in enumerate(rows[:1044])}
    rows=rows[1044:];idx={k[0]:i for i,k in enumerate(rows)}
    assert len(small)==1044 and len(idx)==len(rows)==12346
    sl=gzip.decompress((five/'slacks.txt.gz').read_bytes()).splitlines()
    assert [s.split()[0] for s in sl]==(five/'hosts.g6').read_bytes().splitlines()
    cert=json.loads((five/'certificate.json').read_text())
    den=35000*(cert['scale']<<cert['factor_bits'])**2*int(cert['correction_denominator'])
    mt=int(certs[0]['m']);assert mt>=0
    W=[z['weights'].tolist() for z in certs[1:]]
    assert all(min(map(min,w))>=0 for w in W)
    n=40320;ratios=[(0,Q(3,25)),(85,Q(169,200)),(135,Q(9,10))]
    worst=Q(0);eq=0
    for pos,(g,opp,F,obj,*arr) in enumerate(rows):
        s=Q(int(sl[idx[opp]].split()[1]),den);eq+=s==0
        code=sl[pos].split()[0]
        target=Q(F*180,n)
        assert (F*180)%1440==0
        ig=Q(obj,n*10**14)+Q(mt,2**40)*(target-Q(1120645562,10**10))+Q(arr[8],n<<80)
        assert ig<-Q(2,10**6)
        worst=min(worst,-ig) if worst else -ig
        adj=[set() for i in range(8)]
        for j in range(8):
            for i in range(j):
                k=j*(j-1)//2+i
                if (code[1+k//6]-63)>>(5-k%6)&1:adj[i].add(j);adj[j].add(i)
        for h,(m,c) in enumerate(ratios):
            extra=0
            if m:
                for l,ind in enumerate(arr[:8]):
                    w=W[h][small[ind]]
                    for j in range(8):
                        if j!=l:extra+=int(w[len(adj[j]-{l})])*(1000*(j in adj[l])-m)
            gap=s-c*target-Q(extra,56000<<38)-Q(arr[9+h],n<<80)
            assert gap==0 if not s else gap>Q(1,11000)
    assert eq==37 and worst==Q(32587542449982632939093558171,15495265021916023357440000000000000)
    print('Independent replay',len(rows),'hosts,',eq,'joint equalities. Minimum seed margin',worst)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:verify(replay(Path(folder)))
