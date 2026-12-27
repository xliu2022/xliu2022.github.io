"""Additional checks of the submitted data. Does not import the original verifiers.
Run with python -I Stars_audit/recheck.py from the extracted directory.
All scripts are run in isolated mode with assertions enabled.
"""
from pathlib import Path
from hashlib import sha256
import subprocess,sys
base=Path(__file__).resolve().parent
paper=base.parent/'Stars'
manifest=(paper/'SHA256SUMS.txt').read_text(encoding='ascii')
for line in manifest.splitlines():
    expected,name=line.split('  ',1)
    if sha256((paper/name).read_bytes()).hexdigest()!=expected:
        raise ValueError('File has changed: '+name)
print('Input file manifest OK',flush=True)
cases=['independent_j4','frames','audit_transition','audit_j5','audit_frame','audit_charge','audit_marked','links','large']
for case in sys.argv[1:] or cases:
    if case not in cases: raise ValueError(case)
    print('Running '+case,flush=True)
    result=subprocess.run([sys.executable,'-I','-B','-X','utf8','-u',str(base/(case+'.py'))],cwd=base,stdout=subprocess.PIPE)
    result.check_returncode()
    rows=result.stdout.decode('utf8').splitlines()
    if rows!=(base/(case+'.txt')).read_text(encoding='utf8').splitlines():
        print(result.stdout.decode('utf8'))
        raise ValueError('Printed output differs from the archived run: '+case)
    print('PASS '+case,flush=True)
print('All selected review checks passed.')
