import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scan import build, ratio

for L,bc in [(6,'P'),(6,'O'),(8,'P')]:
    Dv,Ndd,ends,K=build(L,bc,L//2,L//2)
    for U in [0,1,4,8]:
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=12,which='SA',tol=1e-9)
        order=np.argsort(e); e=e[order]; v=v[:,order]
        rs=[]
        for i in range(len(e)):
            nd,D,r=ratio(v[:,i],Ndd,Dv)
            rs.append((round(float(e[i]),4), round(r,4), round(D,4)))
        print(bc,L,'U',U,rs, flush=True)
