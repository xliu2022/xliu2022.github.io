"""Replay all theorem certificates, using scratch for every generated file."""
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import argparse,gzip,json,os,shutil,subprocess,sys

ROOT=Path(__file__).resolve().parent
C=ROOT/'certificates'
def main(sage,threads,skip_moves):
    if not __debug__:raise RuntimeError('Enable assertions')
    env=dict(os.environ,PYTHONOPTIMIZE='',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(threads))
    def run(cmd):
        result=subprocess.run([str(x) for x in cmd],cwd=ROOT,env=env,check=True,text=True,stdout=subprocess.PIPE)
        return result.stdout
    def equal(output,ref):assert json.loads(output)==json.loads(ref.read_text()),str(ref)
    def stdout_tests():
        for command,ref in [
            ([sys.executable,'source/f22_seed_and_defects.py'],ROOT/'source/defect_check.json'),
            ([sys.executable,'combinatorial/check_defects.py'],ROOT/'experiments/independent-defects.json'),
            ([sys.executable,'colored/moment_counterexample.py'],C/'moment-counterexample.json'),
            ([sys.executable,'combinatorial/verify_repair.py'],C/'verified-repair.json'),
            ([sys.executable,'combinatorial/audit_repair.py'],C/'independent-repair.json'),
            ([sage,'-python','combinatorial/verify_recursion.py'],C/'verified-recursion.json'),
        ]:equal(run(command),ref)
        if not skip_moves:equal(run([sys.executable,'combinatorial/partition.py']),ROOT/'experiments/moves.json')
        print('Combinatorial counts, moment example, repair and algebra passed.',flush=True)
    with TemporaryDirectory(prefix='F22-verify-') as d:
        tmp=Path(d)
        env['DOT_SAGE']=str(tmp/'sage-user')
        (tmp/'sage-user').mkdir()
        def root_tests():
            run(['g++','-O3','-std=c++17','colored/profile_bound.cpp','-o',tmp/'profiles'])
            equal(run([tmp/'profiles','colored/root-terms.tsv','10000','50','290']),C/'profile.json')
            equal(run([sys.executable,'colored/verify_profiles.py']),C/'independent-profiles.json')
            print('Both colored-root verifiers passed.',flush=True)
        def primary():
            run([sage,'-python','seed/check_all.py','--threads',str(threads),'--output',tmp/'report.json'])
            equal((tmp/'report.json').read_text(),C/'verified-sdp.json')
            for name in ['seed-host-scores.txt.gz','edge-host-scores.txt.gz']:
                assert gzip.decompress((C/name).read_bytes())==gzip.decompress((tmp/name).read_bytes())
            print('All 12,346 seed and edge rows passed under permutation enumeration.',flush=True)
        def independent():
            run([sys.executable,'seed/verify_independent.py','--threads',str(threads),'--output',tmp/'independent.json'])
            equal((tmp/'independent.json').read_text(),C/'independent-sdp.json')
            print('Independent root-subset enumeration agreed on every exact score.',flush=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs=[pool.submit(f) for f in (primary,independent,root_tests,stdout_tests)]
            for job in jobs:job.result()
    print('PASS: F22 local-refinement certificate suite.',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=12)
    p.add_argument('--sage',default=os.environ.get('F22_SAGE') or shutil.which('sage') or '/home/dell/sage/sage')
    p.add_argument('--skip-move-tests',action='store_true',help='omit the finite descent regression (irrelevant to the analytic first variation)')
    args=p.parse_args();assert args.threads>0;main(args.sage,args.threads,args.skip_move_tests)
