import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build
for L,bc in [(6,'P'),(10,'P'),(8,'O')]:
    states,Dv,K,Kp=build(L,bc)
    deg=np.diff(Kp.indptr).astype(float)
    print('==',bc,L)
    for U in [0,1,2,3,4,5,6,8,10,12,16,20,30]:
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-9); v=v[:,0]
        w=v*v
        D=float(np.dot(w,Dv)); ad=float(np.dot(w,deg)); kp=abs(float(v@Kp@v))
        print(U,'<deg>/(2D)',round(ad/(2*D),5),'|Kp|/D',round(kp/D,5),'|Kp|/<deg>',round(kp/ad,5),flush=True)
