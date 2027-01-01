import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])

Us=np.linspace(0.1,12,48)
for L,bc in [(6,'P'),(8,'O'),(10,'P'),(10,'O'),(4,'O')]:
    states,Dv,K,Kp=build(L,bc)
    worst=(-1,None)
    for U in Us:
        H=(K.astype(float)+float(U)*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]
        for i,j in bonds_of(L,bc):
            R=rdm2(states,v,L,i,j)
            kloc=abs(float(np.trace(R@Hp)))
            dloc=float(np.sum(np.diag(R)*delta))
            ratio=kloc/dloc
            if ratio>worst[0]:
                worst=(ratio,(float(U),(i,j)))
    print(bc,L,'fine max',round(worst[0],6),'at',worst[1],flush=True)
