import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])

for L,bc in [(12,'O'),(14,'P')]:
    states,Dv,K,Kp=build(L,bc)
    print(bc,L,'dim',len(states),flush=True)
    worst=(-1,None)
    for U in [1.0,1.5,2.0,2.5,3.0]:
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-9); v=v[:,0]
        D=float(np.dot(v*v,Dv)); kp=abs(float(v@Kp@v))
        local=0
        for i,j in bonds_of(L,bc):
            R=rdm2(states,v,L,i,j)
            kloc=abs(float(np.trace(R@Hp)))
            dloc=float(np.sum(np.diag(R)*delta))
            local=max(local, kloc/dloc)
        print(bc,L,'U',U,'maxbond',round(local,6),'global |Kp|/D',round(kp/D,6),flush=True)
        if local>worst[0]: worst=(local,U)
    print('worst',worst,flush=True)
