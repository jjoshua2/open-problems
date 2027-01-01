import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])

for L,bc,U in [(8,'P',2.0),(4,'P',2.0),(12,'P',2.0),(6,'P',2.5)]:
    states,Dv,K,Kp=build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-10); v=v[:,0]
    print('==',bc,L,U,'Kp',float(v@Kp@v),'D',float(np.dot(v*v,Dv)))
    bonds=[(k,k+1) for k in range(L-1)]+[(L-1,0)]
    s=0
    for i,j in bonds:
        R=rdm2(states,v,L,i,j)
        kloc=float(np.trace(R@Hp))
        dloc=float(np.sum(np.diag(R)*delta))
        s += kloc
        print(f'  bond {(i,j)} Hp={kloc:.6f} delta={dloc:.6f} ratio={abs(kloc)/dloc:.6f}')
    print('  sum Hp', s)
