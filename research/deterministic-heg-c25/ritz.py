import os
os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
import sys,math,json,gzip
C=int(sys.argv[1]);rows={}
td=np.fromfile(f"kinetic_C{C}.bin",dtype="<i4")
r=np.fromfile(f"entries_C{C}.bin",dtype=[("row","<i4"),("col","<i4"),("value","<f8")])
N=14
V=coo_matrix((r["value"],(r["row"],r["col"])),shape=(len(td),len(td))).tocsr()
T=diags(td.astype(np.float64),format="csr")
print(C,"dimension",V.shape[0],"nnz",V.nnz,"symmetric",(V-V.T).nnz==0,flush=True)
# All relevant registered densities. Strict two-SE winning thresholds.
listed={.1:(106.92948866,.002609573),.2:(25.41102697,.0006915331),.3:(10.69814504,.0003394357),.4:(5.68202367,.0013035871),.5:(3.412684,4.2857142857142855e-6),.6:(2.21813027,.0001615682),.7:(1.51500656,.0001272345),.8:(1.07090813,.0000752593),.9:(.77542578,.0000565335),1.:(.5688507142857143,.00000142857142857)}
for rs in [.5,.7,.8,.9,1.]:
 L=(4*math.pi*N/3)**(1/3)*rs
 H=2*math.pi**2/L**2*T+1/(math.pi*L)*V
 v0=np.random.default_rng(20261224).normal(size=V.shape[0])
 e,v=eigsh(H,k=1,which="SA",tol=2e-10,v0=v0)
 res=np.linalg.norm(H@v[:,0]-e[0]*v[:,0])/N
 E=e[0]/N-2.837297479480619/(2*L)
 a,b=listed[rs]
 print("rs",rs,"E",E,"delta",a-E,"se",(a-E)/b,"residual",res,flush=True)
 if E < a-2*b:
  rows[f"{rs:g}"]=[int(round(x*10**12)) for x in v[:,0]]
if rows:
 with gzip.open(f"winning_C{C}.json.gz","wt",compresslevel=9) as f:
  json.dump({"cutoff_squared":C,"dimension":V.shape[0],"rows":rows},f,separators=(",",":"))
 print("Winners",list(rows),flush=True)
