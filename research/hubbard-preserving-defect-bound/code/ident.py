import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build

def onsite_sign(occ,i):
    # even: -1 unless double; odd: -1 if empty
    if i%2==0:
        return 1 if occ==3 else -1
    else:
        return -1 if occ==0 else 1

def Sdiag(states,L):
    s=np.ones(len(states))
    for n,(up,dn) in enumerate(states):
        p=1
        for i in range(L):
            occ=((up>>i)&1)+2*((dn>>i)&1)
            p*=onsite_sign(occ,i)
        s[n]=p
    return s

for L,bc,U in [(6,'P',2.5),(6,'O',2.0),(4,'O',2.0),(8,'O',1.5)]:
    states,Dv,K,Kp=build(L,bc)
    Kc=K-Kp
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-12); v=v[:,0]
    S=Sdiag(states,L)
    # check S Kp S = -Kp
    Kp2=(Kp.multiply(S[:,None])).multiply(S[None,:])
    Kc2=(Kc.multiply(S[:,None])).multiply(S[None,:])
    print(bc,L,'flip Kp',np.max(np.abs((Kp2+Kp).data)) if (Kp2+Kp).nnz else 0,'keep Kc',np.max(np.abs((Kc2-Kc).data)) if (Kc2-Kc).nnz else 0)
    H0=(Kc.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e0=eigsh(H0,k=1,which='SA',tol=1e-12)[0][0]
    kp=float(v@Kp@v); D=float(np.dot(v*v,Dv))
    print('  E',e[0],'E0',e0,'E0-E',e0-e[0],'|Kp|',abs(kp),'D',D,'|Kp|/D',abs(kp)/D)
