"""Half-filled PA exact noninteracting control, using filled-shell Slater determinants."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, ctypes as c
from pathlib import Path
from itertools import combinations
lib=c.CDLL(str(Path(__file__).parent/'ed_momentum.so'))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');lib.init.argtypes=[c.c_int];lib.init.restype=c.c_int;lib.project.argtypes=[D,D];lib.apply.argtypes=[D,D,c.c_double]
n=lib.init(8)
bits=sorted(sum(1<<i for i in ids) for ids in combinations(range(16),8));idx={b:i for i,b in enumerate(bits)}
T=np.zeros((16,16))
for x in range(4):
 for y in range(4):
  i=4*x+y
  for j,t in [(4*((x+1)%4)+y,-1),(4*x+(y+1)%4,(1 if y==3 else -1))]:
   T[i,j]=T[j,i]=t
ev,V=np.linalg.eigh(T);assert ev[7]<0<ev[8]
A=V[:,:8]
orbit=[[sum(1<<(((i//4+dx)%4)*4+(i%4+dy)%4) for i in range(16) if b>>i&1) for dx in range(4) for dy in range(4)] for b in bits]
reps=np.array([idx[min(o)] for o in orbit]);roots=np.unique(reps);sizes=np.array([(reps==r).sum() for r in roots])
occ=np.array([[i for i in range(16) if b>>i&1] for b in bits])
det=np.linalg.det(A[occ]);v=(det[roots]*np.sqrt(sizes))[:,None]*det[None,:]
v=np.ascontiguousarray(v.ravel());v/=np.linalg.norm(v);p=np.empty_like(v);lib.project(v,p)
hv=np.empty_like(v);lib.apply(v,hv,0)
E=float(np.dot(v,hv));expected=2*sum(ev[:8]);res=np.linalg.norm(hv-E*v)
print('analytic free E',expected,'reduced E',E,'residual',res,'projection error',np.linalg.norm(p-v))
assert abs(expected-E)<1e-10 and res<1e-10 and np.linalg.norm(p-v)<1e-10
