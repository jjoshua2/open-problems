"""Replay the exact archived witness with the credited bundled operator enumerator."""
import os, runpy, sys
from pathlib import Path
p=Path(__file__).resolve().parent
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,str(p/'source'))
sys.argv=[str(p/'exact_finite.py'),'8','8','28','ext36',str(p/'candidate_2500.npz'),str(p/'replayed.json')]
runpy.run_path(str(p/'exact_finite.py'),run_name='__main__')
assert (p/'replayed.json').read_bytes()==(p/'exact2500.json').read_bytes()
print('Exact archived certificate reproduced')
