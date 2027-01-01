import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])

cases=[]
for L,bc in [(4,'O'),(4,'P'),(6,'O'),(6,'P'),(8,'O'),(8,'P'),(10,'O'),(10,'P'),(12,'P')]:
    cases.append((L,bc))

Us=[0.25,0.5,1,1.5,2,2.5,3,4,5,6,8,10,16]
for L,bc in cases:
    states,Dv,K,Kp=build(L,bc)
    worst=(-1e9,None)
    for U in Us:
        if U==0:
            continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10)
        v=v[:,0]
        D=float(np.dot(v*v,Dv))
        kp=float(v@Kp@v)
        for i,j in bonds_of(L,bc):
            R=rdm2(states,v,L,i,j)
            kloc=float(np.trace(R@Hp))
            dloc=float(np.sum(np.diag(R)*delta))
            ratio=abs(kloc)/dloc if dloc>1e-14 else 0.0
            if ratio>worst[0]:
                worst=(ratio,(U,(i,j),kloc,dloc,abs(kp)/D))
    print(bc,L,'max |k_b|/delta_b',round(worst[0],6),'at U,bond,k,delta,global',worst[1],flush=True)
