import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M=0.5*np.diag(delta)-Hp
ev,W=np.linalg.eigh(M)

def weights(R):
    occ=np.real(np.diag(W.T@R@W))
    A=S=T=0.0
    for k in range(16):
        e=ev[k]
        if e < -0.25: A += occ[k]
        elif e > 1.25: S += occ[k]
        elif e > 0.5: T += occ[k]
    return A,S,T

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])

for L,bc in [(6,'P'),(10,'P'),(6,'O'),(8,'O')]:
    states,Dv,K,Kp=build(L,bc)
    print('==',bc,L)
    for U in [0,0.5,1,2,3,4,5,6,8,12,20]:
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,vv=eigsh(H,k=1,which='SA',tol=1e-10); v=vv[:,0]
        D=float(np.dot(v*v,Dv))
        Ndd=Ssum=0.0
        for bond in bonds_of(L,bc):
            R=rdm2(states,v,L,*bond)
            A,S,T=weights(R)
            Ndd += T; Ssum += S
        print(f'  U={U:4.1f} D-Ndd={D-Ndd:+.5f} Ssum={Ssum:.5f} Ssum-(D-Ndd)={Ssum-(D-Ndd):+.5f} Ndd/D={Ndd/D:.4f}')
