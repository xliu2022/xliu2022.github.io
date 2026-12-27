"""Run the four certificate checks for J4, followed by an alternative scalar check."""
import sys, json, subprocess
from pathlib import Path
import numpy, numba
here = Path(__file__).resolve().parent
print("Python",sys.version.split()[0], "NumPy",numpy.__version__,"Numba",numba.__version__,flush=True)
flags=json.loads((here/'frames.json').read_text(encoding='utf8'))
if not (2*flags['num']==flags['den']>0 and flags['bonus']==[15000000000,106800000000] and len(flags['filter'])==29 and all(r[3]==0 for r in flags['filter']) and len(flags['cuts'])==32):
    raise ValueError("Unexpected flag parameters")
del flags
for file in ['verify_frames.py','check_variance.py','trans_check.py','trans_zcheck.py','verify_top.py']:
    print("\n"+file,flush=True)
    subprocess.run([sys.executable,'-B','-I',str(here/file)], cwd=here,check=True)
print("\nAll checks passed.",flush=True)
