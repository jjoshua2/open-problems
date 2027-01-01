import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import eigsh
from sectors import build

def mineig(M):
    n=M.shape[0]
    if n<=500:
        return float(np.linalg.eigvalsh(M.toarray())[0])
    return float(eigsh(M,k=1,which='SA',tol=1e-8,maxiter=8000)[0][0])

for L,bc,U in [(6,'P',2.5),(8,'P',2.0),(6,'O',2.0)]:
    states,Dv,K,Kp=build(L,bc)
    N=len(states)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=2,which='SA',tol=1e-12)
    # eigsh k=2
    order=np.argsort(e)
    e0=e[order[0]]; gap=e[order[1]]-e0
    v=v[:,order[0]]
    D=float(np.dot(v*v,Dv)); kp=float(v@Kp@v)
    base=(2*diags(Dv.astype(float))+Kp.astype(float)).tocsr()
    print(bc,L,U,'gap',round(gap,5),'<2D+Kp>',round(2*D+kp,5),flush=True)
    for lam in [0,1,2,4,8,16,32,64]:
        M=(base + lam*(H - e0*eye(N))).tocsr()
        print('  lam',lam,'min',round(mineig(M),6),flush=True)
