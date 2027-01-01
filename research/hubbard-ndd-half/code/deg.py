import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scan import build, ratio

def check(L,bc,nup,ndn,U):
    Dv,Ndd,ends,K=build(L,bc,nup,ndn)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    k=min(8, H.shape[0]-2)
    e,v=eigsh(H,k=k,which='SA',tol=1e-11)
    order=np.argsort(e); e=e[order]; v=v[:,order]
    e0=e[0]
    idx=[i for i in range(len(e)) if abs(e[i]-e0)<1e-7]
    print(f'{bc}{L} nup={nup} ndn={ndn} U={U} E0={e0:.8f} deg_in_k={len(idx)} next={e[len(idx)]:.8f}')
    for i in idx:
        nd,D,r=ratio(v[:,i],Ndd,Dv)
        print(f'  vec {i} r={r:.6f} Ndd={nd:.5f} D={D:.5f}')
    if len(idx)>1:
        rng=np.random.default_rng(1)
        worst=9
        for t in range(30):
            c=rng.normal(size=len(idx))
            vec=v[:,idx]@c
            vec/=np.linalg.norm(vec)
            nd,D,r=ratio(vec,Ndd,Dv)
            worst=min(worst,r)
        print(f'  min random mixture r={worst:.6f}')

for args in [(4,'P',2,2,0),(8,'P',4,4,0),(12,'P',6,6,0),(4,'P',2,2,0.0),(6,'P',3,3,0),(3,'P',2,1,0),(5,'P',3,2,0)]:
    check(*args)
