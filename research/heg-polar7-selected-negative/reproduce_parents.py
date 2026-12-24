"""Regenerate numerical parent amplitudes from current C36 sparse matrix.
Usage: python reproduce_parents.py [adapt]
After the reference+CID build use no argument; after +15000 use 'adapt'.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
import math,sys
C=36;N=7
r=np.fromfile(f"entries_C{C}.bin",dtype=[("row","<i4"),("col","<i4"),("value","<f8")])
td=np.fromfile(f"kinetic_C{C}.bin",dtype="<i4")
V=coo_matrix((r["value"],(r["row"],r["col"])),shape=(len(td),len(td))).tocsr()
T=diags(td.astype(float),format="csr")
mode="_adapt" if len(sys.argv)>1 and sys.argv[1]=="adapt" else ""
assert len(td)==(23290 if mode else 8290)
for rs in [1,2]:
 L=(4*math.pi*N/3)**(1/3)*rs
 H=2*math.pi**2/L**2*T+1/(math.pi*L)*V
 e,v=eigsh(H,k=1,which="SA",tol=2e-11,v0=np.random.default_rng(20261224).normal(size=V.shape[0]))
 a=v[:,0]*np.sign(v[0,0])
 np.savetxt(f"parent{mode}_rs{rs}.txt",a,fmt="%.17g")
 print("parent",rs,e[0]/N-2.837297479480619/(2*L))
