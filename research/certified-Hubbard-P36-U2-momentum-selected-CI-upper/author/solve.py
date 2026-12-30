"""Sole prospective numerical eigenvector per literal exact selected-CI basis."""
import os,time,sys,resource,json,hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
maxit={'core':160,'union':250}
mode=sys.argv[1];assert mode in maxit
start=time.monotonic()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
n=sum(1 for _ in open(mode+'-masks.tsv'));assert n==3568 if mode=='core' else 3568<n<=36336
ptr=np.fromfile(mode+'-ptr.bin',dtype='<i4');ind=np.fromfile(mode+'-ind.bin',dtype='<i4');val=np.fromfile(mode+'-val.bin',dtype='<i4')
assert len(ptr)==n+1 and ptr[-1]==len(ind)==len(val)<=20_000_000 and ptr[0]==0
assert np.all(np.diff(ptr)>0) and np.min(ind)>=0 and np.max(ind)<n and np.max(np.abs(val))<=5832
# Integer 36H matrix; exact integer values binary64, no threshold.
A=csr_matrix((val.astype(np.float64),ind,ptr),shape=(n,n))
del val,ptr,ind
assert A.has_sorted_indices and A.nnz<=20_000_000
assert np.all(A.diagonal()!=0) or mode=='union' # core physical diag nonzero; union may have zero diagonal.
# Fixed nonzero seeded vector from SplitMix64 integer pseudorandom sequence, not energy evaluated.
def mix(x):
 m=(1<<64)-1
 x=(x+0x9e3779b97f4a7c15)&m;x=((x^(x>>30))*0xbf58476d1ce4e5b9)&m;x=((x^(x>>27))*0x94d049bb133111eb)&m;return x^(x>>31)
if mode=='core':
 v0=np.array([(mix(0x36A2000000000000+i)>>11)/float(1<<53)-.5 for i in range(n)],dtype=np.float64)
else:
 c=np.array([int(x) for x in Path('core-q.txt').read_text().splitlines()],dtype=np.float64)
 assert c.size==3568
 v0=np.zeros(n);v0[:c.size]=c
v0/=np.linalg.norm(v0)
assert np.all(np.isfinite(v0)) and np.linalg.norm(v0)>0
np.asarray(v0,dtype='<f8').tofile(mode+'-v0.bin')
# One preflight timed matvec; no target energy selection or adaptive parameters.
t=time.monotonic();y=A@v0;dt=time.monotonic()-t;assert np.all(np.isfinite(y))
# Conservative 40 Krylov vectors per restart, measured matvec budget under total monitor.
forecast=dt*40*(maxit[mode]+1)
remaining=float(os.environ['DEADLINE_MONOTONIC'])-time.monotonic()
print(mode,'shape',A.shape,'nnz',A.nnz,'first_matvec',dt,'matvec_worst_seconds_est',forecast,'remaining',remaining,'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
assert forecast<remaining-60,'eigensolve budget forecast'
# Exactly one eigsh call, no retry on no convergence; k=1, which=SA, ncv40, tol1e-10.
w,x=eigsh(A,k=1,which='SA',v0=v0,maxiter=maxit[mode],tol=1e-10,ncv=40)
x=x[:,0];assert w.shape==(1,) and np.all(np.isfinite(x)) and np.isfinite(w[0])
# Normalize sign deterministically by maximum absolute element; this does not change energy.
imax=int(np.argmax(np.abs(x))); assert x[imax]!=0
if x[imax]<0:x=-x
np.asarray(x,dtype='<f8').tofile(mode+'-native.bin')
# Exact ties-away quantization from binary64 components relative to exact binary64 max.
m=F.from_float(float(x[imax]));q=[]
for a in x:
 f=F.from_float(float(a))*10**12/m;g=abs(f);k,r=divmod(g.numerator,g.denominator)
 if 2*r>=g.denominator:k+=1
 q.append(k if f>=0 else -k)
assert len(q)==n and max(map(abs,q))==10**12
Path(mode+'-q.txt').write_text('\n'.join(map(str,q))+'\n')
residual=np.linalg.norm(A@x-w[0]*x)
receipt=dict(mode=mode,shape=[n,n],nnz=A.nnz,which='SA',k=1,ncv=40,maxiter=maxit[mode],tol=1e-10,first_matvec_seconds=dt,matvec_worst_seconds_est=forecast,seconds=time.monotonic()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,numeric_projected_E=float(w[0])/36,numeric_projected_residual36=float(residual),native_sha=sha(mode+'-native.bin'),q_sha=sha(mode+'-q.txt'),v0_sha=sha(mode+'-v0.bin'))
Path(mode+'-solve-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2),flush=True)
