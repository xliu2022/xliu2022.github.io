"""An exact eight-point flag audit, including all nine-vertex mismatches."""
from pathlib import Path
import numpy as np,os,sys,tempfile,math
import subprocess
from fractions import Fraction as Q
from markers import eight_map,info

if not __debug__:raise RuntimeError('Assertions required')
O=Path(os.environ['O'])
sys.path[:0]=[str(O/'audit'),str(O),str(Path(os.environ['I'])/'cross')]
import counts
import gram8
import check
D=Path(os.environ['D'])/'eight'
L=Q(38400,637421)
def setup(path):
 ev=gram8.Evaluator(path)
 cat,rs=check.generate()
 source=Path(__file__).with_name('product.cpp').resolve()
 subprocess.run(['g++','-O3','-std=c++17',source,'-o',path/'joint'],check=True)
 subprocess.run([path/'joint',O/'flag/hosts.g6',path/'joint.bin'],check=True)
 assert np.array_equal(rs[2],np.fromfile(path/'joint.bin','i2').reshape(12346,2,156))
 print('Independent 2+6 products agree on all 156 six-graphs and 12346 hosts.',flush=True)
 f,j=counts.counts()[:,:2].T
 assert np.array_equal(rs[2].sum(1)[:,58],f)
 assert np.array_equal(rs[2].sum(1)[:,59],j)
 assert np.array_equal(ev.raw[:,:6].sum(1),f*6)
 assert np.all(ev.raw[:,6:12].sum(1)==168)
 H=counts.seeds.hosts()
 extra=info(H,eight_map(path,O/'flag/hosts.g6'))
 import markers
 markers.audit(path,O/'flag/hosts.g6',extra)
 return ev,rs[2][:,1].astype(object),rs[2].sum(1).astype(object),extra
def polygram(ev,z):
 A=[z[f'A{i}']for i in range(170)]
 if z['m'].shape[0]==1:return [2*ev.eval(A)]
 U=[];V=[];W=[]
 for k,a in enumerate(A):
    assert a.shape[0]==2*int(ev.dims[k])
    x,y=np.vsplit(a,2)
    assert max(abs(int(x.max())),abs(int(x.min())),abs(int(y.max())),abs(int(y.min())))<2**62
    U.append(x);V.append(y);W.append(z[f'A{k+170}'])
 g=ev.eval(U);j=ev.eval(V);r=ev.eval(W)
 t=ev.eval([a+b for a,b in zip(U,V)])-g-j+2*r
 return [2*g,t,2*j]
