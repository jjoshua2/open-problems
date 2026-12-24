import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='3'
import numpy as np, scipy.sparse.linalg as sla, ctypes as c, time,sys,json
from pathlib import Path
lib=c.CDLL(str(Path(__file__).with_suffix('.so')))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int];lib.init.restype=c.c_int
lib.project.argtypes=[D,D]
lib.apply.argtypes=[D,D,c.c_double]
nspin=int(sys.argv[1]) if len(sys.argv)>1 else 8
U=float(sys.argv[2]) if len(sys.argv)>2 else 8.
n=lib.init(nspin)
rng=np.random.default_rng(1501)
def project(v):
 out=np.empty_like(v);lib.project(v,out);return out
v=project(rng.normal(size=n));v/=np.linalg.norm(v)
z=project(rng.normal(size=n));z/=np.linalg.norm(z)
assert np.linalg.norm(project(v)-v)<1e-8
cnt=0;t0=time.time()
def mul(x):
 global cnt
 out=np.empty_like(x);lib.apply(np.ascontiguousarray(x),out,U)
 cnt+=1
 if cnt%10==0:print('mul',cnt,'elapsed',time.time()-t0,flush=True)
 return out
hv=mul(v);hz=mul(z)
print('hermiticity',abs(np.dot(v,hz)-np.dot(z,hv)),'project_err',np.linalg.norm(project(hv)-hv),flush=True)
assert abs(np.dot(v,hz)-np.dot(z,hv))<1e-8
assert np.linalg.norm(project(hv)-hv)<1e-7
del z,hz,hv
A=sla.LinearOperator((n,n),dtype=np.float64,matvec=mul)
e,w=sla.eigsh(A,k=1,ncv=10,v0=v,which='SA',tol=5e-10,maxiter=500)
w=w[:,0].copy()
# Numerical errors could leak into redundant dimensions; project explicitly for Rayleigh/residual.
w=project(w);w/=np.linalg.norm(w)
E=float(np.dot(w,mul(w)));res=float(np.linalg.norm(mul(w)-E*w))
print(json.dumps(dict(n=n,nspin=nspin,U=U,eigenvalue=float(e[0]),E=E,per_site=E/16,residual=res,matvecs=cnt,elapsed_s=time.time()-t0)),flush=True)
