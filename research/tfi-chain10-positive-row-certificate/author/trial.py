from pathlib import Path
from fractions import Fraction
import hashlib,json, math, time, struct
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
N=10; D=1<<N; Q=10**14
src=Path('source.json').read_bytes();assert hashlib.sha1(b'blob '+str(len(src)).encode()+b'\0'+src).hexdigest()=='8fcaee5631b01b641812728017de234ddbdebbdc'
# Each literal open bond contributes -1 for same bits +1 otherwise.
diag=[-(N-1)+2*((s^(s>>1))&((1<<(N-1))-1)).bit_count() for s in range(D)]
rows=[];cols=[];vals=[]
for s in range(D):
 rows.append(s);cols.append(s);vals.append(diag[s])
 for j in range(N): rows.append(s);cols.append(s^(1<<j));vals.append(-1)
H=csr_matrix((np.array(vals,dtype=np.float64),(rows,cols)),shape=(D,D));assert H.nnz==11264 and (H!=H.T).nnz==0
v0=np.ones(D,dtype=np.float64)/math.sqrt(D)
start=time.monotonic();evals,evecs=eigsh(H,k=1,which='SA',v0=v0,ncv=32,tol=1e-13,maxiter=160)
q0=evecs[:,0].copy(); q0*=1 if float(q0.sum())>0 else -1;assert np.all(np.isfinite(q0)) and np.all(q0>0)
Path('native.bin').write_bytes(q0.astype('<f8').tobytes());mx=Fraction.from_float(float(q0.max()));q=[]
for y in q0:
 z=Q*Fraction.from_float(float(y))/mx; q.append((2*z.numerator+z.denominator)//(2*z.denominator))
assert max(q)==Q and min(q)>0;Path('q.txt').write_text('\n'.join(map(str,q))+'\n');qsha=hashlib.sha256(Path('q.txt').read_bytes()).hexdigest()
# Proof uses integer rows only, no numerical eigensolver assertion.
r=[diag[s]*q[s]-sum(q[s^(1<<i)] for i in range(N)) for s in range(D)]
idx=min(range(D),key=lambda s:Fraction(r[s],q[s]));L=Fraction(r[idx],q[idx]); norm=sum(x*x for x in q); mean=sum(x*y for x,y in zip(q,r));U=Fraction(mean,norm)
assert all(r[i]*L.denominator-L.numerator*q[i]>=0 for i in range(D)) and U>=L
lo=Fraction(-25965867,2097152);hi=Fraction(-25965865,2097152);los=Fraction(-20772695,16777216);his=Fraction(-20772693,16777216)
assert lo<L<=U<hi and los<L/N<=U/N<his
fmt=lambda f:str(f.numerator)+'/'+str(f.denominator)
res={'scope':'calibration; exact integer row and Rayleigh proof; no Lean kernel replay','source_sha':'8fcaee5631b01b641812728017de234ddbdebbdc','q_sha256':qsha,'q_min':min(q),'q_max':max(q),'rows':D,'bonds':N-1,'directed_flip_edges':D*N,'lower':fmt(L),'upper':fmt(U),'width':fmt(U-L),'lower_display':float(L),'upper_display':float(U),'width_display':float(U-L),'min_row':idx,'N':str(norm),'H':str(mean),'total_fp32':'0xc1461a95','site_fp32':'0xbf9e7bab','primary_pass':U-L<=Fraction(1,10**8),'stretch_pass':U-L<=Fraction(1,10**12),'numerical_candidate_diagnostic':float(evals[0]),'elapsed_seconds':time.monotonic()-start}
Path('exact.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
