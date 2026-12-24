import os
os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from scipy.special import erfc
import itertools as it,sys,math,gzip,json
C=int(sys.argv[1]) if len(sys.argv)>1 else 24
td=np.fromfile(f"kinetic_C{C}.bin",dtype="<i4")
r=np.fromfile(f"entries_C{C}.bin",dtype=[("row","<i4"),("col","<i4"),("value","<f8")])
N=54;rs=2;omega=.25
V=coo_matrix((r["value"],(r["row"],r["col"])),shape=(len(td),len(td))).tocsr()
T=diags(td.astype(np.float64),format="csr")
s=(4*math.pi*N/(3*omega))**(1/3)*rs
A=np.array([[0,.5,.5],[.5,0,.5],[.5,.5,0]])
B=np.linalg.inv(A).T
m=np.array([p for p in it.product(range(-8,9),repeat=3) if any(p)])
R=np.linalg.norm(m@A,axis=1)
G=np.linalg.norm(m@B,axis=1)
alpha=math.sqrt(2*math.pi)
xi=np.sum(erfc(alpha*R)/R)+(1/(math.pi*omega))*np.sum(np.exp(-math.pi**2*G**2/alpha**2)/G**2)-2*alpha/math.sqrt(math.pi)-math.pi/(omega*alpha**2)
H=2*math.pi**2/s**2*T+1/(math.pi*s*omega)*V
e,v=eigsh(H,k=1,which="SA",tol=2e-10,v0=np.random.default_rng(20261224).normal(size=len(td)))
E=e[0]/N+xi/(2*s)
print("N",N,"dim",len(td),"nnz",V.nnz,"symmetric",(V-V.T).nnz==0)
print("s",s,"xi_primitive",xi,"HF",H[0,0]/N+xi/(2*s))
print("rs",rs,"E",E,"residual_Ha_per_e",np.linalg.norm(H@v[:,0]-e[0]*v[:,0])/N,flush=True)
with gzip.open("coefficients.json.gz","wt",compresslevel=9) as f:
 json.dump({"N":N,"cutoff_squared":C,"rs":"2","dimension":len(td),"coeffs":[int(round(x*10**12)) for x in v[:,0]]},f,separators=(",",":"))
