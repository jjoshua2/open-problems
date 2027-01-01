import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build
for L,bc in [(6,'P'),(10,'P'),(8,'P'),(12,'P'),(6,'O'),(8,'O'),(10,'O'),(4,'O'),(4,'P')]:
    states,Dv,K,Kp=build(L,bc)
    deg=np.diff(Kp.indptr).astype(float)
    best=(-1,None); bestr=(-1,None)
    for U in np.arange(0,10.01,0.5):
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]
        w=v*v
        D=float(np.dot(w,Dv))
        ad=float(np.dot(w,deg))
        kp=abs(float(v@Kp@v))
        if D>0 and ad/(2*D)>best[0]: best=(ad/(2*D),float(U),ad,D)
        if D>0 and kp/D>bestr[0]: bestr=(kp/D,float(U))
    print(bc,L,'max <deg>/(2D)',round(best[0],5),'U',best[1],'max |Kp|/D',round(bestr[0],5),'U',bestr[1],flush=True)
