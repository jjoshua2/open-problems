import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
idx={s:q for q,s in enumerate(states2)}
pairs=[((0,1),(1,0)),((0,2),(2,0)),((1,3),(3,1)),((2,3),(3,2))]

def stats(R):
    dd=sum(R[q,q]*((a not in (1,2))+(b not in (1,2))) for q,(a,b) in enumerate(states2))
    two=sum(R[q,q] for q,(a,b) in enumerate(states2) if a not in (1,2) and b not in (1,2))
    # physical preserving: sectors uses positive sign? We'll compute magnitude from coherence
    mag=0
    bondw=antiw=0
    for a,b in pairs:
        ia,ib=idx[a],idx[b]
        pa,pb,coh=R[ia,ia],R[ib,ib],R[ia,ib]
        # physical matrix element sign unknown; magnitude of kinetic = 2|coh| if |matrix|=1
        mag += 2*abs(coh)
        # occupations of symmetric/antisymmetric
        sym=(pa+pb)/2+coh
        asym=(pa+pb)/2-coh
        bondw += max(sym,asym)  # larger mode
        antiw += min(sym,asym)
    return dd,two,mag,bondw,antiw

for L,bc in [(6,'P'),(10,'P'),(8,'O'),(6,'O')]:
    states,Dv,K,Kp=build(L,bc)
    worst=-1e9
    info=None
    for U in np.arange(0,8.01,0.5):
        if U==0 and bc=='P' and L%4==0: continue
        H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
        e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
        bonds=[(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])
        for i,j in bonds:
            R=rdm2(states,v,L,i,j)
            dd,two,mag,bondw,antiw=stats(R)
            # candidate: bondw - 3 antiw - 2 two
            val=bondw - 3*antiw - 2*two
            if val>worst:
                worst=val; info=(U,(i,j),bondw,antiw,two,mag,dd,mag/dd if dd else None)
    print(bc,L,'max(bond-3anti-2two)',round(worst,5),'at',info,flush=True)
