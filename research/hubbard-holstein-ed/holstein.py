"""Sparse variational ED in uniformly displaced phonon Fock subspace."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="3"
import numpy as np, scipy.sparse.linalg as sla, ctypes as c, json,time,argparse
from fractions import Fraction
from math import factorial
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('--L',type=int,default=8);ap.add_argument('--nf',type=int,default=4)
ap.add_argument('--U',type=float,default=8);ap.add_argument('--w',type=float,default=.25);ap.add_argument('--g',type=float,default=.5)
ap.add_argument('--m',nargs='+',type=int,default=[0,1,2,3,4,5])
ap.add_argument('--certify',action='store_true')
ap.add_argument('--seed',type=int,default=2534);ap.add_argument('--out',default='holstein_results.json')
a=ap.parse_args()
lib=c.CDLL(str(Path(__file__).parent/'holstein.so'))
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');I=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int,c.c_int,c.c_int];lib.init.restype=c.c_int;lib.nphon.restype=c.c_int
lib.phonon_codes.argtypes=[I];lib.apply.argtypes=[D,D,c.c_double,c.c_double,c.c_double]
Q=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
lib.exact_rayleigh.argtypes=[Q,c.c_int,c.c_int,c.c_int,c.c_int,c.c_char_p,c.c_char_p,c.c_int]
lib.exact_rayleigh.restype=c.c_int
rng=np.random.default_rng(a.seed)
records=[];oldv=oldcodes=None
for m in a.m:
 n=lib.init(a.L,a.nf,m);npn=lib.nphon();codes=np.empty(npn,dtype=np.int32);lib.phonon_codes(codes)
 if oldv is None:
  v=rng.normal(size=n)
 else:
  ix={int(s):j for j,s in enumerate(codes)}
  sel=np.array([ix[int(s)] for s in oldcodes]);v=np.zeros((n//npn,npn))
  v[:,sel]=oldv.reshape((n//npn,len(oldcodes)));v=np.ascontiguousarray(v.ravel())
 v/=np.linalg.norm(v);oldv=None;oldcodes=None
 count=0;t=time.time()
 def mul(x):
    global count
    out=np.empty_like(x);lib.apply(np.ascontiguousarray(x),out,a.U,a.w,a.g)
    count+=1
    if count%25==0:print('cap',m,'matvec',count,'sec',time.time()-t,flush=True)
    return out
 z=rng.normal(size=n);z/=np.linalg.norm(z);hz=mul(z);hv=mul(v)
 de=abs(np.dot(z,hv)-np.dot(v,hz));assert de<1e-9,(m,de)
 del z,hz,hv
 A=sla.LinearOperator((n,n),dtype=np.float64,matvec=mul)
 e,vec=sla.eigsh(A,k=1,ncv=10,v0=v,which='SA',tol=5e-10,maxiter=600)
 del v
 v=np.ascontiguousarray(vec[:,0]);del vec
 E=float(np.dot(v,mul(v))/np.dot(v,v));res=float(np.linalg.norm(mul(v)-E*v)/np.linalg.norm(v))
 rec=dict(L=a.L,nf=a.nf,U=a.U,w=a.w,g=a.g,cap=m,dimension=n,E=E,site=E/a.L,residual=res,matvecs=count,seconds=time.time()-t,hermiticity_error=de)
 if a.certify:
    # This picks a rational trial vector; the exact arithmetic below is independent of eigsh.
    F=np.array([np.prod([factorial((int(z)>>(4*j))&15) for j in range(a.L)]) for z in codes],dtype=np.int64)
    amp=np.ascontiguousarray(np.rint(v.reshape(-1,npn)*(1e10/np.sqrt(F))[None,:]).astype(np.int64).ravel())
    U,w,g=map(lambda z:Fraction(str(z)),(a.U,a.w,a.g))
    ints=[4*U,4*w,4*g,4*(a.L-4*a.nf)*g*g/w]
    assert all(q.denominator==1 for q in ints),ints
    aa=c.create_string_buffer(100);bb=c.create_string_buffer(100)
    assert lib.exact_rayleigh(amp,*map(int,ints),aa,bb,100)
    cert=Fraction(int(aa.value),int(bb.value))
    k=10**9; ceiling=Fraction(-((-cert.numerator*k)//cert.denominator),k)
    rec.update(exact_Rayleigh=str(cert),certified_upper_total=str(ceiling),certified_upper_float=float(ceiling))
    assert abs(float(cert)-E)<1e-7
 print(json.dumps(rec),flush=True);records.append(rec);Path(a.out).write_text(json.dumps(records,indent=2))
 if len(records)>1:assert E<=records[-2]['E']+1e-8
 oldv=v;oldcodes=codes
