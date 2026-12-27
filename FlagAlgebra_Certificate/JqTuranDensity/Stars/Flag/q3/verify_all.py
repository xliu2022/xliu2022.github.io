"""Run with Python 3.10+ in the extracted directory, using only the standard library."""
from pathlib import Path
from subprocess import run
from sys import executable
base=Path(__file__).resolve().parent
for name in ('check_numbers','check_frame','check_charge','check_partition'):
    print('Running',name,flush=True)
    run([executable,'-I',str(base/(name+'.py'))],check=True,cwd=base)
print('All computations passed. See the order-three section of the article for the mathematical argument.')
