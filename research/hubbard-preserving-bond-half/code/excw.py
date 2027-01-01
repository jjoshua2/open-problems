import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M=0.5*np.diag(delta)-Hp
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

states,Dv,K,Kp=build(6,'P')
for U in [1.0,2.5]:
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=12,which='SA',tol=1e-10)
    order=np.argsort(e)
    print('== P6 U',U)
    for n in order:
        vec=v[:,n]
        D=float(np.dot(vec*vec,Dv))
        kp=float(vec@Kp@vec)
        R=rdm2(states,vec,6,0,1)
        A,S,T,Z=weights(R)
        kloc=abs(float(np.trace(R@Hp)))
        dloc=float(np.sum(np.diag(R)*delta))
        print(f'  n={n} E={e[n]:.4f} |Kp|/D={abs(kp)/D:.4f} bond={kloc/dloc:.4f} A={A:.4f} S={S:.4f} T={T:.4f} 2T+3S-A={2*T+3*S-A:+.4f}')
