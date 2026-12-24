"""Replay saved certificates with the credited bundled source; no reoptimization."""
import os,sys,runpy
from pathlib import Path
p=Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
assert len(sys.argv)==2 and sys.argv[1] in ('2','4','6')
u=sys.argv[1]
sys.path[:0]=[str(p),str(p/'source')]
sys.argv=[str(p/'exact_finite.py'),'8',u,'32','ext36_ph',str(p/f'U{u}_600.npz'),str(p/f'replayed{u}.json')]
runpy.run_path(str(p/'exact_finite.py'),run_name='__main__')
assert (p/f'replayed{u}.json').read_bytes()==(p/f'U{u}_exact.json').read_bytes()
print(f'Exact U={u} certificate reproduced')
