import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
idx={s:q for q,s in enumerate(states2)}
lab={0:'.',1:'u',2:'d',3:'X'}
# build local changing kinetic
Hc=np.zeros((16,16))
for q,s in enumerate(states2):
    for bit in (1,2):
        for a,b in ((0,1),(1,0)):
            A=s[a];B=s[b]
            if (A&bit) and not (B&bit):
                t=list(s); t[a]=A^bit; t[b]=B|bit; t=tuple(t)
                Dc=lambda x: sum(1 for o in x if o==3)
                if Dc(s)!=Dc(t):
                    Hc[idx[t],q] += -1

def row(R):
    dd=sum(R[q,q]*((a not in (1,2))+(b not in (1,2))) for q,(a,b) in enumerate(states2))
    two=sum(R[q,q] for q,(a,b) in enumerate(states2) if a not in (1,2) and b not in (1,2))
    zero=sum(R[q,q] for q,(a,b) in enumerate(states2) if a in (1,2) and b in (1,2))
    ch=sum(R[q,q] for q,(a,b) in enumerate(states2) if ((a not in (1,2))+(b not in (1,2)))==1)
    kp=float(np.trace(R@Hp))
    kc=float(np.trace(R@Hc))
    return dd,two,zero,ch,kp,kc

for L,bc,U in [(6,'P',2.5),(6,'P',0.0),(6,'P',8.0),(10,'P',2.0),(8,'O',2.0),(6,'O',2.0)]:
    states,Dv,K,Kp=build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
    bonds=[(k,k+1) for k in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    print('==',bc,L,U)
    for i,j in bonds:
        R=rdm2(states,v,L,i,j)
        dd,two,zero,ch,kp,kc=row(R)
        print(f'  bond {i}{j} delta {dd:.4f} two {two:.4f} zero {zero:.4f} ch {ch:.4f} kp {kp:.4f} kc {kc:.4f} |kp|/d {abs(kp)/dd:.4f} kc/d {kc/dd:.4f}')
