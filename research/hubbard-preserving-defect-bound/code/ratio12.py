import numpy as np, time
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from sectors import build
for L,bc in [(12,'P'),(12,'O')]:
    t=time.time()
    states,Dv,K,Kp=build(L,bc)
    print(bc,L,'dim',len(states),'build',round(time.time()-t,1),flush=True)
    best=(0,None)
    for U in [1.0,1.5,2.0,2.5,3.0]:
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]
        D=float(np.dot(v*v,Dv)); kp=float(v@Kp@v)
        r=abs(kp)/D
        if r>best[0]: best=(r,U)
        print(bc,L,U,'D',round(D,6),'Kp',round(kp,6),'ratio',round(r,6),flush=True)
    print('best',best,flush=True)
