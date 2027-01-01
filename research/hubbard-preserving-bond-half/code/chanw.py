import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M = 0.5*np.diag(delta) - Hp
ev,W=np.linalg.eigh(M)

def weights(R):
    occ=np.real(np.diag(W.T@R@W))
    A=S=T=Z=0.0
    for k in range(16):
        e=ev[k]
        if e < -0.25: A += occ[k]
        elif e > 1.25: S += occ[k]
        elif e > 0.5: T += occ[k]
        else: Z += occ[k]
    return A,S,T,Z

for L,bc,U,bond in [(6,'P',2.5,(0,1)),(6,'P',0.5,(0,1)),(6,'P',8,(0,1)),(8,'O',1.5,(3,4)),(4,'O',0.0,(1,2)),(10,'P',2,(0,1))]:
    states,Dv,K,Kp=build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
    R=rdm2(states,v,L,*bond)
    A,S,T,Z=weights(R)
    k=abs(float(np.trace(R@Hp)))
    dloc=float(np.sum(np.diag(R)*delta))
    print(f'{bc}{L} U={U} A={A:.5f} S={S:.5f} T={T:.5f} Z={Z:.5f} A-S={A-S:.5f} |k|={k:.5f} 2T+3S-A={2*T+3*S-A:.5f} margin={(dloc/2-k):.5f}')
