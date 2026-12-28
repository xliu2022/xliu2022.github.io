"""Rebuild every table in a temporary directory and check all inequalities."""
import argparse, os, subprocess, sys, tempfile, time, re
from pathlib import Path
import numpy as np
if not __debug__:
    raise RuntimeError("Assertions must be on.")
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument("jobs",type=int,nargs="?",default=6,help="max independent workers (default 6)")
parser.add_argument("--part",choices=("all","seed","local","finite"),default="all")
args=parser.parse_args()
assert 1<=args.jobs<=256 and sys.version_info>=(3,10) and np.dtype(int).itemsize==8
os.chdir(root)
os.environ.update(P6_WORKERS=str(args.jobs),OMP_NUM_THREADS=str(args.jobs))
begin=time.monotonic()
def run(*argv,read=None,write=None,duplicate=False):
    cmd=[str(x)for x in argv]
    print(">",' '.join(cmd).replace(str(temp),"$WORK").replace(sys.executable,"python3"),flush=True)
    with (open(temp/read,"rb") if read else open(os.devnull,"rb")) as src:
        if write:
            with open(temp/write,"wb") as dest:
                subprocess.run(cmd,stdin=src,stdout=dest,check=True)
            if duplicate: print((temp/write).read_text(),end="",flush=True)
        else: subprocess.run(cmd,stdin=src,check=True)
def py(*args,**kwargs):run(sys.executable,"-B","-u",*args,**kwargs)
def build(name,target,*flags,folder="core"):
    run("g++","-O3","-std=c++17","-march=native","-fopenmp","-fsanitize=undefined",
        "-fno-sanitize-recover=all",*flags,folder+"/"+name+".cpp","-o",temp/target)

with tempfile.TemporaryDirectory(prefix="prism-P6-") as dest:
    temp=Path(dest)
    os.environ["P6_LOGS"]=dest
    print('P6 verification',args.part,'jobs',args.jobs,'Python',sys.version.split()[0],'numpy',np.__version__)
    run('g++','-dumpfullversion')
    if args.part in ("seed","all"):
        py("seed/verify.py",write="standalone",duplicate=True)
        py("seed/alternative.py")
    if args.part in ("local","all"):
        py("core/prism.py")
        py("core/profiles.py",temp/"terms")
        py("core/background.py",temp/"back")
        py("check/from_path.py",temp)
        build("tensor","tensor.so","-shared","-fPIC")
        py("core/coeffs.py",temp)
        py("check/signed.py",temp)
        build("margin","margin")
        run(temp/"margin",temp,"75","24","51",write="grid")
        assert (temp/"grid").read_bytes()==(root/"tables/grid").read_bytes()
        build("matrices","matrices",folder="check")
        run(temp/"matrices",temp)
        py("check/minima.py",temp)
        build("residual","residual")
        run(temp/"residual",write="residual.log",duplicate=True)
        run("g++","-O3","-std=c++17","-fopenmp","-fsanitize=undefined","-fno-sanitize-recover=all",
            "check/covers.cpp","-o",temp/"covers")
        run(temp/"covers",write="covers.log")
        rc=re.findall(r"^m=([0-9]) code=([0-9]+) covers=[0-9]+ peak=([0-9]+)/8 cap=([0-9]+)",
                      (temp/"residual.log").read_text(),re.M)
        cc=re.findall(r"^([0-9]) ([0-9]+) ([0-9]+) ([0-9]+)$",(temp/"covers.log").read_text(),re.M)
        assert sorted(rc)==sorted(cc) and len(rc)==30
        print((temp/"covers.log").read_text().splitlines()[-1])
        print("PASS identical peaks and caps for all 30 four- and five-point classes.")
        build("one","one")
        run(temp/"one",read="back")
        build("vertex","vertex")
        run(temp/"vertex",temp/"terms",write="vtab")
        assert (temp/"vtab").read_bytes()==(root/"tables/vtab").read_bytes()
        build("vertices","vertices",folder="check")
        run(temp/"vertices",temp/"terms",temp/"vtab")
        py("core/endgame.py",temp)
        py("check/boxes.py",temp)
    if args.part in ("finite","all"):py("core/finite.py")
print("PASS",args.part,"elapsed",round(time.monotonic()-begin,2),"seconds",flush=True)
