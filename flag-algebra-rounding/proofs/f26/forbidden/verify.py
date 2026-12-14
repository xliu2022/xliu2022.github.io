"""Cold replay for the new F26 results, independent of the floating-point optimization files."""
import argparse,json,tempfile,os
from time import monotonic
from pathlib import Path
from fractions import Fraction as F
from patterns import HERE,ROOT,L,write_table,census
from check_certificate import audit
from independent import run as other_rows
from check_stars import audit as star_audit
from local_audit import witnesses
import sys
sys.path.insert(0,str(ROOT/'seed'))
from second import main as rooted
if not __debug__:raise RuntimeError('Run with Python assertions enabled.')
def check(file,x):assert json.loads((HERE/file).read_text())==json.loads(json.dumps(x)),file
def main(n):
    start=monotonic()
    with tempfile.TemporaryDirectory() as t:
        tmp=Path(t);one=tmp/'roots';two=tmp/'permutations';one.mkdir();two.mkdir()
        assert census()[0]=={'missing':[12,0,0],'extra':[4,6,2]}
        write_table(tmp/'patterns.tsv');assert (tmp/'patterns.tsv').read_bytes()==(HERE/'patterns.tsv').read_bytes()
        print('PASS every single edit, primality, and the complete detector table',flush=True)
        rooted(one,n,[]);data=one/'data'
        check('structure/verified.json',audit(data,HERE/'structure'))
        check('structure/independent.json',other_rows(HERE/'structure',n,two));print('PASS rational certificate by two integer host enumerators',flush=True)
        assert len(witnesses())==45 and star_audit()==3066
        print('PASS endpoint and free-pair weights on all 3066 supports',flush=True)
    print('PASS all new certificates. Elapsed seconds',round(monotonic()-start,2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--threads',type=int,default=32);main(p.parse_args().threads)
