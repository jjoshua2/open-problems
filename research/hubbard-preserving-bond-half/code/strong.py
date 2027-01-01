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

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])

Us=[0,0.5,1,1.5,2,2.5,3,4,6,8,12]
for L,bc in [(4,'O'),(6,'O'),(6,'P'),(8,'O'),(8,'P'),(10,'O'),(10,'P')]:
    states,Dv,K,Kp=build(L,bc)
    worst_half=(1e9,None)
    worst_strong=(1e9,None)
    worst_T=(1e9,None)
    for U in Us:
        if bc=='P' and L%4==0 and U==0:
            continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]
        for bond in bonds_of(L,bc):
            R=rdm2(states,v,L,*bond)
            A,S,T,Z=weights(R)
            half=2*T+3*S-A
            strong=2*T-A
            # T compared with A/2
            if half<worst_half[0]: worst_half=(half,(U,bond,A,S,T))
            if strong<worst_strong[0]: worst_strong=(strong,(U,bond,A,T,S))
    print(bc,L,'min 2T+3S-A',round(worst_half[0],5),'at',worst_half[1])
    print('   min 2T-A',round(worst_strong[0],5),'at',worst_strong[1], flush=True)
