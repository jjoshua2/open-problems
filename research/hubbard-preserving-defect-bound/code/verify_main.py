import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build

def onsite_sign(occ,i):
    if i%2==0:
        return 1 if occ==3 else -1
    return -1 if occ==0 else 1

def Sdiag(states,L):
    s=np.ones(len(states))
    for n,(up,dn) in enumerate(states):
        p=1.0
        for i in range(L):
            occ=((up>>i)&1)+2*((dn>>i)&1)
            p*=onsite_sign(occ,i)
        s[n]=p
    return s

def ndd_op(states,L,bc):
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    out=np.zeros(len(states)); ends=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        defect=[]
        for i in range(L):
            o=((up>>i)&1)+2*((dn>>i)&1)
            defect.append(o not in (1,2))
        out[n]=sum(1 for i,j in bonds if defect[i] and defect[j])
        ends[n]=defect[0]+defect[-1]
    return out,ends

def maxabs(M):
    M=M.tocsr()
    return float(np.max(np.abs(M.data))) if M.nnz else 0.0

print('gauge and degree identities')
for L,bc,U in [(4,'O',2.0),(4,'P',2.0),(6,'O',2.0),(6,'P',2.5),(8,'O',2.0),(8,'P',2.0),(10,'P',2.0),(10,'O',2.0)]:
    states,Dv,K,Kp=build(L,bc)
    Kc=(K-Kp).tocsr()
    S=Sdiag(states,L)
    Kp2=Kp.multiply(S[:,None]).multiply(S[None,:])
    Kc2=Kc.multiply(S[:,None]).multiply(S[None,:])
    deg=np.diff(Kp.indptr).astype(float)
    Ndd,ends=ndd_op(states,L,bc)
    if bc=='P':
        ident=np.max(np.abs(deg-(4*Dv-2*Ndd)))
    else:
        ident=np.max(np.abs(deg-(4*Dv-ends-2*Ndd)))
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]; w=v*v
    D=float(np.dot(w,Dv)); kp=float(v@Kp@v); ad=float(np.dot(w,deg)); nd=float(np.dot(w,Ndd))
    print(f'{bc}{L} U={U} flipKp={maxabs(Kp2+Kp):.1e} keepKc={maxabs(Kc2-Kc):.1e} deg_ident={ident:.1e} Kp={kp:.6f} |Kp|/D={abs(kp)/D:.6f} deg/D={ad/D:.6f} Ndd/D={nd/D:.6f}')
