import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scan import build, ratio

def check(L,bc,nup,ndn,U):
    Dv,Ndd,ends,K=build(L,bc,nup,ndn)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    k=min(6, H.shape[0]-2)
    e,v=eigsh(H,k=k,which='SA',tol=1e-11)
    order=np.argsort(e); e=e[order]; v=v[:,order]
    e0=e[0]
    idx=[i for i in range(len(e)) if abs(e[i]-e0)<1e-7]
    msg=[]
    for i in idx:
        nd,D,r=ratio(v[:,i],Ndd,Dv)
        msg.append(round(r,6))
    worst=min(msg) if msg else None
    if len(idx)>1:
        rng=np.random.default_rng(2)
        for t in range(40):
            c=rng.normal(size=len(idx))+1j*rng.normal(size=len(idx))
            vec=v[:,idx]@c
            # ratio uses real square? if complex, probability |psi|^2
            w=np.abs(vec)**2
            w=w/w.sum()
            D=float(np.dot(w,Dv)); nd=float(np.dot(w,Ndd))
            worst=min(worst, nd/D)
    print(f'{bc}{L} ({nup},{ndn}) U={U} deg={len(idx)} ratios={msg} worst_mix={worst:.6f} gap_next={e[len(idx)]-e0:.3e}', flush=True)

for L in [5,7,9]:
    for U in [0,0.5,1,2,4,8]:
        check(L,'P',(L+1)//2,(L-1)//2,U)
        check(L,'O',(L+1)//2,(L-1)//2,U)
