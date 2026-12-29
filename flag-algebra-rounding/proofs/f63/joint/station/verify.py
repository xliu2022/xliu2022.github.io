from rewiring import *
from rules import rules,make
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
import subprocess,os,sys
def verify():
    a=raw()
    with TemporaryDirectory()as t:
        p=Path(t)
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-fopenmp','-std=c++17',BASE/'quick.cpp','-o',p/'quick'],check=True)
        subprocess.run([p/'quick',HOSTS,p/'table'],check=True)
        y=np.fromfile(p/'table',dtype='i8').reshape(12346,1206)
    eq,alls=rules()
    def get(L):
        A=make(y,L)
        return tuple(v for i,v in enumerate(L) if A[:,i].min()<0)
    assert get(eq)==EQUAL and len(get(alls))==468
    assert np.array_equal(a,make(y,EQUAL))
    print('Independent 12346 x 7 rewiring counts agree')
if __name__=='__main__':verify()
