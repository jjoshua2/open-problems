import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
for L,bc in [(6,'P'),(10,'P'),(8,'O'),(12,'O'),(6,'O'),(4,'O'),(4,'P')]:
    states,Dv,K,Kp=build(L,bc)
    worst=(0,None)
    wc=(0,None)
    for U in np.arange(0,6.01,0.5):
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-12); v=v[:,0]
        bonds=[(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])
        for (i,j) in bonds:
            R=rdm2(states,v,L,i,j)
            probs=[((a,b),R[q,q]) for q,(a,b) in enumerate(states2)]
            ch=sum(p for (a,b),p in probs if ((a not in (1,2))+(b not in (1,2)))==1)
            dd=sum(p*((a not in (1,2))+(b not in (1,2))) for (a,b),p in probs)
            kp=abs(np.trace(R@Hp))
            if dd>0 and kp/dd>worst[0]: worst=(kp/dd,(U,(i,j)))
            if dd>0 and ch/dd>wc[0]: wc=(ch/dd,(U,(i,j)))
    print(bc,L,'max |kpres|/delta',round(worst[0],4),worst[1],'max channel/delta',round(wc[0],4),wc[1],flush=True)
