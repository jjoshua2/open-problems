import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M = 0.5*np.diag(delta) - Hp
ev,W=np.linalg.eigh(M)

def onsite(occ,i):
    if i%2==0:
        return 1 if occ==3 else -1
    return -1 if occ==0 else 1

def Sdiag(states,L):
    s=np.ones(len(states))
    for n,(up,dn) in enumerate(states):
        p=1.0
        for i in range(L):
            occ=((up>>i)&1)+2*((dn>>i)&1)
            p*=onsite(occ,i)
        s[n]=p
    return s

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

for L,bc,U in [(6,'P',2.5),(6,'O',2.0)]:
    states,Dv,K,Kp=build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
    Sg=Sdiag(states,L)
    bonds=[(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    print(bc,L,U)
    for bond in bonds:
        R=rdm2(states,v,L,*bond)
        Rg=rdm2(states,Sg*v,L,*bond)
        A,S,T,Z=weights(R)
        Ag,Sg_,Tg,Zg=weights(Rg)
        print(f'  {bond} gs A={A:.4f} S={S:.4f} T={T:.4f} | gauged A={Ag:.4f} S={Sg_:.4f} T={Tg:.4f}')
