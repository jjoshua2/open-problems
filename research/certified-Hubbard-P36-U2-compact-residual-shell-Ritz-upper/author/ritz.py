"""One fixed compact kinetic-shell Ritz proposal, exact final arbitrary-integer Rayleigh."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np, json,time,resource,hashlib
start=time.monotonic()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
N=[int(x) for x in Path('projected-N.tsv').read_text().splitlines()]
T=[list(map(int,line.split())) for line in Path('projected-T.tsv').read_text().splitlines()]
G=len(N);assert 2<=G<=114 and all(a>0 for a in N) and len(T)==G and all(len(x)==G for x in T)
assert all(T[i][j]==T[j][i] for i in range(G) for j in range(G))
assert N[0]==266945264147128364931076372 and T[0][0]==-390408960564279644926807316748
# Symmetric binary64 proposal; exact physical moments already frozen. No alternative eigensolve.
norm=np.sqrt(np.asarray(N,dtype=np.float64))
A=np.zeros((G,G),dtype=np.float64)
for i in range(G):
 for j in range(i,G):A[i,j]=A[j,i]=float(T[i][j])/(36.*norm[i]*norm[j])
assert np.all(np.isfinite(A)) and np.array_equal(A,A.T)
eig,v=np.linalg.eigh(A);assert np.all(np.isfinite(eig)) and np.all(np.isfinite(v))
c=v[:,0].copy();imax=int(np.argmax(np.abs(c)))
if c[imax]<0:c=-c
a=c/norm
assert np.all(np.isfinite(a)) and max(map(abs,a))>0
np.savez('ritz-native.npz',lowest=eig[0],v=c,a=a)
# Exact ties-away from binary64 scalar coefficients, normalized by exact max magnitude.
m=max(abs(F.from_float(float(x))) for x in a)
s=[]
for x in a:
 f=F.from_float(float(x))*(2**40)/m;g=abs(f);k,r=divmod(g.numerator,g.denominator)
 if 2*r>=g.denominator:k+=1
 s.append(k if f>=0 else -k)
assert len(s)==G and max(map(abs,s))==2**40
Path('scalar-q.txt').write_text('\n'.join(map(str,s))+'\n')
# Actual physical integer wavefunction is Q_i=s_group*p_i. Use only exact integer projected data.
NN=sum(x*x*n for x,n in zip(s,N));HH=sum(s[i]*T[i][j]*s[j] for i in range(G) for j in range(G))
assert NN>0
E=F(HH,36*NN)
z=E*10**10;k=-((-z.numerator)//z.denominator);upper=F(k,10**10)
assert E<=upper and upper-E<F(1,10**10)
parent=F(json.loads(Path('parent-exact.json').read_text())['raw_total'])
assert parent==F('-32534080047023303743900609729/800835792441385094793229116')
lower=F('-41.849568');assert E>=lower, 'contradicts independently certified lower'
res=dict(groups=G,native_sha=sha('ritz-native.npz'),scalar_q_sha=sha('scalar-q.txt'),numeric_ritz_diagnostic=float(eig[0]),N=str(NN),H36=str(HH),raw_total=str(E),raw_display=float(E),outward_total=str(upper),outward_display=f'{k/10**10:.10f}',parent_raw=str(parent),improvement_parent=str(parent-E),improvement_display=float(parent-E),strictly_better=E<parent,material_gate='-411/10',material_pass=E<=F('-41.1'),stretch_gate='-413/10',stretch_pass=E<=F('-41.3'),known_lower=str(lower),width_outward=str(upper-lower),seconds=time.monotonic()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
Path('exact-receipt.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2),flush=True)
