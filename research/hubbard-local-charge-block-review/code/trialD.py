import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
import sys
sys.path.insert(0,'/workspace/hub180/work')
from sectors import build

for L,bc in [(4,'O'),(6,'O'),(6,'P'),(8,'O'),(10,'O'),(10,'P')]:
    states,Dv,K,Kp=build(L,bc)
    if bc=='P' and L%4==0:
        print(bc,L,'degenerate skip')
        continue
    H=K.astype(float).tocsr()
    e,v=eigsh(H,k=2,which='SA',tol=1e-11)
    order=np.argsort(e)
    v=v[:,order[0]]
    D=float(np.dot(v*v,Dv))
    print(bc,L,'gap',float(e[order[1]]-e[order[0]]),'D',D,'L/4',L/4,'E',float(e[order[0]]),'K',float(v@(K@v)))
