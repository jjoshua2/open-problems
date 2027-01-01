import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scan import build, popcount

def states_of(L,nup,ndn):
    ups=[u for u in range(1<<L) if popcount(u)==nup]
    dns=[d for d in range(1<<L) if popcount(d)==ndn]
    return [(u,d) for u in ups for d in dns]

def inc_ops(L,bc,states):
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    neigh=[[] for _ in range(L)]
    for i,j in bonds:
        neigh[i].append(j); neigh[j].append(i)
    inc=np.zeros(len(states)); Ndd=np.zeros(len(states)); D=np.zeros(len(states))
    for n,(up,dn) in enumerate(states):
        occ=[((up>>i)&1)+((dn>>i)&1) for i in range(L)]
        defect=[o!=1 for o in occ]
        D[n]=sum(o==2 for o in occ)
        inc[n]=sum(sum(defect[j] for j in neigh[i]) for i in range(L) if occ[i]==2)
        Ndd[n]=sum(1 for i,j in bonds if defect[i] and defect[j])
    return inc,Ndd,D

for L,bc,nup,ndn,U in [(5,'P',3,2,0),(5,'P',3,2,4),(7,'P',4,3,4),(6,'P',3,3,4),(4,'P',2,2,0),(8,'P',4,4,0)]:
    Dv,Ndd0,ends,K=build(L,bc,nup,ndn)
    states=states_of(L,nup,ndn)
    inc,Ndd,D=inc_ops(L,bc,states)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=4,which='SA',tol=1e-11)
    order=np.argsort(e); e=e[order]; v=v[:,order]
    idx=[i for i in range(4) if abs(e[i]-e[0])<1e-7]
    print(f'{bc}{L} U={U} deg={len(idx)}')
    rng=np.random.default_rng(3)
    vecs=[v[:,i] for i in idx]
    for t in range(8):
        c=rng.normal(size=len(idx))
        vec=sum(ci*vi for ci,vi in zip(c,vecs))
        w=vec*vec; w/=w.sum()
        print(f'  inc={float(w@inc):.6f} Ndd={float(w@Ndd):.6f} diff={float(w@(inc-Ndd)):.2e} D={float(w@D):.6f}')
