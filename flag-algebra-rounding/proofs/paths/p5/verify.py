"""Full verification, Python 3.10+ with NumPy. All tests use exact arithmetic."""
import subprocess, sys
from pathlib import Path
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Run without -O or PYTHONOPTIMIZE.")
p=Path(__file__).resolve().parent
assert F(2520*120,20**5-20)==F(720,7619)
for name in ('weighted/johnson.py','anchor/check.py','local/structure.py','local/cube.py',
             'local/weight.py','local/base.py','local/loss.py','local/thresholds.py'):
    f=p/name
    print('\n----',name,'----',flush=True)
    subprocess.run([sys.executable,'-B','-u',f.name],cwd=f.parent,check=True)
print('\nPASS. All finite checks for P5, including the two finite-size errors for n >= 10^14.')
