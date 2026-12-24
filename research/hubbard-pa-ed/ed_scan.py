"""Run all four half-filled mixed-boundary Hubbard couplings, warmed across U."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='3'
import numpy as np, scipy.sparse.linalg as sla, ctypes as c, time,sys,json
from pathlib import Path
lib=c.CDLL(str(Path(__file__).parent/'ed_momentum.so'))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int];lib.init.restype=c.c_int
lib.project.argtypes=[D,D];lib.apply.argtypes=[D,D,c.c_double]
n=lib.init(8)
rng=np.random.default_rng(518871)
def project(v):
 out=np.empty_like(v);lib.project(v,out);return out
v=project(rng.normal(size=n));v/=np.linalg.norm(v)
records=[]
for U in map(float,sys.argv[1:] or (2,4,6,8)):
 cnt=0;t=time.time()
 def mul(x):
    global cnt
    out=np.empty_like(x);lib.apply(np.ascontiguousarray(x),out,U)
    cnt+=1
    if cnt%10==0:print('U',U,'mul',cnt,'elapsed',time.time()-t,flush=True)
    return out
 A=sla.LinearOperator((n,n),dtype=np.float64,matvec=mul)
 e,w=sla.eigsh(A,k=1,ncv=10,v0=v,which='SA',tol=5e-10,maxiter=500)
 v=project(w[:,0].copy());del w
 v/=np.linalg.norm(v)
 E=float(np.dot(v,mul(v)));res=float(np.linalg.norm(mul(v)-E*v))
 rec=dict(n=n,nspin=8,U=U,eigenvalue=float(e[0]),E=E,per_site=E/16,residual=res,matvecs=cnt,elapsed_s=time.time()-t)
 records.append(rec);print(json.dumps(rec),flush=True)
 (Path(__file__).parent/'ed_scan_results.json').write_text(json.dumps(records,indent=2))
