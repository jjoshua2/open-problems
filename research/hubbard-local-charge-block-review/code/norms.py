import numpy as np
from scipy.sparse.linalg import eigsh, svds
import sys
sys.path.insert(0, '/workspace/hub180/work')
from sectors import build

def opnorm(B):
    if B.shape[0]==0 or B.nnz==0:
        return 0.0
    # largest singular value
    if min(B.shape)==1:
        return float(np.linalg.norm(B.toarray()))
    try:
        s=svds(B.astype(float), k=1, return_singular_vectors=False, tol=1e-10)
        return float(s[0])
    except Exception:
        return float(np.linalg.norm(B.toarray(), 2))

for L,bc in [(4,'O'),(4,'P'),(6,'O'),(6,'P'),(8,'O'),(8,'P')]:
    states,Dv,K,Kp=build(L,bc)
    # split K into preserving and changing by sector
    print('==',bc,L,'dim',len(states))
    sectors=sorted(set(int(x) for x in Dv))
    for m in sectors:
        sel=np.where(Dv==m)[0]
        B=Kp[sel][:,sel]
        nrm=opnorm(B)
        bound=4*m
        print(f'  pres m={m} norm={nrm:.6f} bound={bound} ok={nrm<=bound+1e-8}')
        if m+1 in sectors or True:
            src=np.where(Dv==m)[0]
            dst=np.where(Dv==m+1)[0]
            if len(src) and len(dst):
                # changing block from m to m+1
                Kc=(K-Kp)
                B2=Kc[dst][:,src]
                nrm2=opnorm(B2)
                bound2=np.sqrt(8*L*(m+1))
                print(f'  inc m={m}->{m+1} norm={nrm2:.6f} bound={bound2:.6f} ok={nrm2<=bound2+1e-8}')
