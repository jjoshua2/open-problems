import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
exec(open('rdm.py').read().split('for L,bc,U in')[0])

def free_G(L,bc):
    h=np.zeros((L,L))
    for i in range(L-1):
        h[i,i+1]=h[i+1,i]=-1.0
    if bc=='P':
        h[0,L-1]=h[L-1,0]=-1.0
    ev,B=np.linalg.eigh(h)
    occ=L//2
    gap=ev[occ]-ev[occ-1]
    G=B[:,:occ]@B[:,:occ].T
    return G,gap,ev

for L,bc in [(4,'O'),(6,'O'),(6,'P'),(8,'O'),(10,'O'),(10,'P'),(12,'O'),(14,'P'),(20,'O'),(22,'P')]:
    G,gap,ev=free_G(L,bc)
    if gap<1e-8:
        print(bc,L,'degenerate shell, skip', 'gap', gap)
        continue
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if bc=='P' else [])
    rows=[]
    for i,j in bonds:
        g=G[i,j]
        # density
        ni=G[i,i]; nj=G[j,j]
        # defect probability for one site: 1 - n_up - n_down + 2 n_up n_down, spins identical
        defi=1-2*ni+2*ni*ni
        defj=1-2*nj+2*nj*nj
        # but two-site defect expectation needs joint? delta = <def_i>+<def_j>, each site separately. OK if formula uses site marginals.
        delta_b=defi+defj
        kp=2*(-g+4*g**3)
        rows.append((abs(kp), delta_b, abs(kp)/delta_b, g, ni))
    mx=max(rows, key=lambda r:r[2])
    print(bc,L,'max |k|/delta',round(mx[2],6),'|k|',round(mx[0],6),'delta',round(mx[3] and mx[1],6),'G',round(mx[3],6),'n',round(mx[4],6))
