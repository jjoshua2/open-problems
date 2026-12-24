"""Replay the saved exact finite certificates; credited operator enumerator bundled."""
import os,sys,runpy
from pathlib import Path
p=Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
assert len(sys.argv)==3 and tuple(sys.argv[1:]) in (('4','2'),('6','6'),('6','8'))
L,u=sys.argv[1:];n=int(L)**2//2;name=f'L{L}_U{u}'
sys.path[:0]=[str(p),str(p/'source')]
sys.argv=[str(p/'exact_finite.py'),L,u,str(n),'ext36_ph',str(p/f'{name}_2000.npz'),str(p/f'replayed_{name}.json')]
runpy.run_path(str(p/'exact_finite.py'),run_name='__main__')
assert (p/f'replayed_{name}.json').read_bytes()==(p/f'{name}_exact.json').read_bytes()
print(name,'exact archive replay reproduced')
