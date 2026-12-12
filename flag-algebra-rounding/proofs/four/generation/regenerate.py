"""Generate an order-eight witness from scratch in a separate working directory."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
CERT=HERE.parent/'certificate'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workdir',type=Path,help='directory for numerical arrays and the new witness')
    args=parser.parse_args()
    work=args.workdir.resolve()
    work.mkdir(parents=True,exist_ok=True)
    # Local solver caches are tied to a particular enumeration and BLAS build.
    # Fresh runs get their own subdirectory, including on repeated invocations.
    import tempfile
    work=Path(tempfile.mkdtemp(prefix='c44-run-',dir=work))
    print('Working directory',work,flush=True)

    def stage(name,*args,threads=1):
        env=dict(os.environ,OPENBLAS_NUM_THREADS=str(threads),MKL_NUM_THREADS=str(threads))
        print('Running',name,*args,flush=True)
        subprocess.run([sys.executable,'-u',str(HERE/name),*map(str,args)],cwd=work,env=env,check=True)

    stage('host_data.py')
    for source,name,input_path,output_path in [
        (CERT/'flag_products.cpp','products','all.g6','all.bin'),
        (HERE/'root_vectors.cpp','vectors',None,'roots.bin')
    ]:
        exe=work/name
        subprocess.run(['c++','-O3','-std=c++17',str(source),'-o',str(exe)],check=True)
        with (work/output_path).open('wb') as out:
            if input_path is None:
                subprocess.run([exe],stdout=out,check=True)
            else:
                with (work/input_path).open('rb') as hosts:
                    subprocess.run([exe],stdin=hosts,stdout=out,check=True)
    stage('kernels.py')
    stage('fit.py',0.0001,0.00005,1200)
    stage('polish.py',0.00008,0.00004,0.8,1600,threads=5)
    stage('rounding.py',threads=8)
    stage('export.py')
    generated=work/'certificate.json.gz'
    print('Checking the generated witness',generated,flush=True)
    subprocess.run([sys.executable,str(CERT/'verify.py'),'--data',str(generated)],check=True)
    print('Verified regenerated certificate',generated,flush=True)


if __name__=='__main__':
    main()
