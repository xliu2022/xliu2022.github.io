"""Run all finite checks for C7 through C10. See README.md for requirements."""
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from fractions import Fraction as Q
from math import factorial

FILES = {7:('flag8',10**11),8:('path8',10**11),9:('p8-only',10**12),10:('p9-only',10**7)}
WANT = {
    7:Q(51407672800777392667783,8400000000000000000000000),
    8:Q(7570517713141519800037,3150000000000000000000000),
    9:Q(2362690330719746127691887,280000000000000000000000000),
    10:Q(4143423247291,1120000000000000)
}
SHA256 = {
    7: "c923b423c52ba07566a8e6787665677ef0e279c55ef7a62093f26cd6be61c81e",
    8: "313419b92e161eef1e25cdfedab44e0ab2d91a7ba3cc6c05a6fdd3d081f8aeee",
    9: "725b84a8c5625163850e3865a7fc309cf75bcf6a578e83909c7ec4f4c69109f9",
    10: "673ba39d6fa365b1a6a05e6133526f0436ffe1ae41b70d46a5707b5b4ffc593d",
}
HERE = Path(__file__).resolve().parent

def require(cond):
    if not cond: raise ArithmeticError('Certificate check failed')

def unique_keys(values):
    require(len({k for k,v in values})==len(values))
    return dict(values)

def integer(x,lo,hi):
    require(type(x) is int and lo <= x <= hi)
    return x

def convert(k,f):
    file,B = FILES[k]
    path = HERE/(file+'.json.gz')
    print(f"Checking C{k} with {path.name}", flush=True)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256[k]:
        raise ValueError(f"Unexpected checksum for {path.name}")
    data = json.loads(gzip.decompress(raw),object_pairs_hook=unique_keys)
    n = 9 if k==10 else 8
    require(integer(data['n'],8,9)==n and integer(data['base'],1,10**12)==B)
    if k in (7,8): require(data['weight']==({7:[3,25],8:[1,4]}[k]))
    if k==9: require(data['target']=='P8')
    hosts = data['hosts']
    require(type(hosts)==list and len(hosts)==(12346 if n==8 else 274668))
    print(k,n,B,len(hosts),file=f)
    for h in hosts: print(integer(h,0,2**(n*(n-1)//2)-1),file=f)
    rootlist=data['roots']
    require(type(rootlist)==list)
    count=0
    for t in range(n%2,n,2):
        records=[row for row in rootlist if row[0]==t]
        print(t,len(records),file=f)
        for record in records:
            count+=1
            size,mask,*payload = record
            require(integer(size,0,n-2)==t)
            integer(mask,0,2**(t*(t-1)//2)-1)
            if n==9:
                ids,mat=payload
            else:
                mat,=payload
                ids=list(range(len(mat)))
            require(len(ids)==len(set(ids))==len(mat) and len(ids)<2000)
            width=len(mat[0]) if mat else 0
            require(0<=width<=1100)
            print(mask,len(ids),width,file=f)
            for i,row in zip(ids,mat):
                require(len(row)==width)
                integer(i,0,1999)
                limit=25*10**6 if n==9 else 4*10**12
                require(all(type(x) is int and abs(x)<=limit for x in row))
                print(i,*row,file=f)
    require(count==len(rootlist))
    return B,n

def run(exe,k):
    with tempfile.TemporaryDirectory() as td:
        name=Path(td)/'input'
        with name.open('w',encoding='ascii') as f: scale,n=convert(k,f)
        with name.open('rb') as f:
            proc=subprocess.run([str(exe)],stdin=f,stdout=subprocess.PIPE,check=True)
    out=proc.stdout.decode('ascii').split()
    require(len(out)==3)
    num,den,mask=map(int,out)
    require(den==factorial(n)*scale**2)
    bound=Q(num,den)
    print('C',k,'maximum',bound,'at mask',mask,flush=True)
    require(bound==WANT[k])
    ref=Q(factorial(k),k**k-k)
    if k==7: error=Q(175,3)*(bound/ref-1)
    elif k==8: error=32*(bound/ref-1)
    else: error=k*(bound/Q(factorial(k-1),k**(k-2))-1)
    lim={7:Q(5,1000),8:Q(5,1000),9:Q(105,10000),10:Q(1,5)}[k]
    print('structural upper bound',error,'<',lim,'strict margin',lim-error,flush=True)
    require(0<=error<lim)
    print('PASS',k,flush=True)

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        sys.exit("Use Python with assertions enabled. Remove -O and PYTHONOPTIMIZE.")
    if sys.version_info < (3, 10):
        sys.exit("Python 3.10 or later is required.")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp).resolve() / "gram"
        compiler = os.environ.get("CC", "cc")
        subprocess.run([compiler, "-O3", "-std=c11", "-ftrapv",
                        str(HERE / "gram.c"), "-o", str(exe)], check=True)
        for k in (7, 8, 9, 10):
            run(exe, k)
    for name in ("reduction.py", "words.py", "check_criterion20ab.py"):
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, "-B", str(HERE / name)], check=True)
    print("All finite checks passed for C7, C8, C9 and C10.")


if __name__ == "__main__":
    main()
