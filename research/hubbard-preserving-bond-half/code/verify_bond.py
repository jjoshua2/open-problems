import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])
M = 0.5*np.diag(delta) - Hp
ev,W = np.linalg.eigh(M)

def weights(R):
    occ = np.real(np.diag(W.T @ R @ W))
    A=S=T=0.0
    for k in range(16):
        e=ev[k]
        if e < -0.25: A += occ[k]
        elif e > 1.25: S += occ[k]
        elif e > 0.5: T += occ[k]
    return A,S,T

def bonds_of(L,bc):
    return [(k,k+1) for k in range(L-1)] + ([(L-1,0)] if bc=='P' else [])

print('local eigenvalues', np.round(np.unique(np.round(ev,8)),6))
max_id = 0.0
max_ratio = 0.0
for L,bc,U in [(4,'O',1.5),(6,'O',2.0),(6,'P',2.5),(8,'O',1.5),(8,'P',2.0),(10,'O',1.5),(10,'P',2.0)]:
    states,Dv,K,Kp = build(L,bc)
    H=(K.astype(float)+U*diags(Dv.astype(float))).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
    D=float(np.dot(v*v,Dv)); kp=float(v@Kp@v)
    sk=sd=ss=ndd=0.0
    local=0.0
    for bond in bonds_of(L,bc):
        R=rdm2(states,v,L,*bond)
        A,S,T=weights(R)
        kloc=float(np.trace(R@Hp))
        dloc=float(np.sum(np.diag(R)*delta))
        max_id=max(max_id, abs(kloc-(A-S)), abs(dloc-(A+S+2*T)))
        sk += kloc; sd += dloc; ss += S; ndd += T
        local=max(local, abs(kloc)/dloc)
    max_ratio=max(max_ratio, local)
    print(f'{bc}{L} U={U} id_ok local={local:.6f} sumHp={sk:.6f} -Kp={-kp:.6f} sumdelta={sd:.6f} 4D={4*D:.6f} Ndd+S={ndd+ss:.6f} D={D:.6f} margin={ndd+ss-D:.6f}')
print('max identity residual', max_id)
print('max scanned bond ratio', max_ratio)

# free fermion formula check
def free_G(L,bc):
    h=np.zeros((L,L))
    for i in range(L-1):
        h[i,i+1]=h[i+1,i]=-1.0
    if bc=='P':
        h[0,L-1]=h[L-1,0]=-1.0
    evl,B=np.linalg.eigh(h)
    occ=L//2
    return B[:,:occ]@B[:,:occ].T, evl[occ]-evl[occ-1]

for L,bc in [(6,'O'),(6,'P'),(8,'O'),(10,'P')]:
    G,gap=free_G(L,bc)
    if gap<1e-8:
        print(bc,L,'degenerate'); continue
    states,Dv,K,Kp=build(L,bc)
    H=K.astype(float).tocsr()
    e,v=eigsh(H,k=1,which='SA',tol=1e-11); v=v[:,0]
    errs=[]
    for i,j in bonds_of(L,bc):
        R=rdm2(states,v,L,i,j)
        kloc=float(np.trace(R@Hp))
        dloc=float(np.sum(np.diag(R)*delta))
        g=G[i,j]
        formula=2*(-g+4*g**3)
        # Hp trace is opposite the physical preserving kinetic, magnitude |formula|
        errs.append((abs(abs(kloc)-abs(formula)), abs(dloc-1)))
    print(bc,L,'U0 max | |k|-|formula| |', max(x[0] for x in errs), 'max |delta-1|', max(x[1] for x in errs))
print('analytic max 2/(3*sqrt(3))', 2/(3*np.sqrt(3)))
