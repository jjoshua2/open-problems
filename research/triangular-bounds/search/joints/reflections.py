"""Store the large gate G (256 x 256, orthogonal) in few digits.

1. Its columns are written between product states of the eight spins: eigenvectors V of the density matrices of the four spins of each strip next to the seam,
   sorted by their weights p.  Columns with a small weight hardly matter and are kept with fewer digits: step d0 / sqrt(p + 1e-5).
2. G is taken apart into 256 reflections.  Number k has 256-k entries, the direction of column k in the space that the columns before it leave.  Whatever the
   rounded entries are, the product is orthogonal, and the 32640 free numbers of G are stored once instead of twice.
`columns` returns the whole numbers, `gate` (large_gate in run.py) builds the matrix back.  With d0 = 1e-4: 29 kB instead of 74 kB, energy 0.000015 higher."""
import numpy as np
def columns(Gv,step):
    """Gv: G times V in the order of the weights; step: one per column"""
    n=len(Gv); R=Gv.copy(); out=[]
    for k in range(n):
        x=R[k:,k]; q=np.rint(x/step[k]).astype(int)
        if not q.any(): q[np.argmax(abs(x))]=1 if x[np.argmax(abs(x))]>0 else -1
        out.append(q); y=q/np.linalg.norm(q); s=1. if y[0]<0 else -1.; v=y.copy(); v[0]-=s; R[k:,:]-=np.outer(v,2/(v@v)*(v@R[k:,:]))
    return out
def gate(columns_):
    n=len(columns_); M=np.eye(n); refl=[]
    for k,q in enumerate(columns_): y=q/np.linalg.norm(q); s=1. if y[0]<0 else -1.; v=y.copy(); v[0]-=s; refl.append((v,2/(v@v))); M[k,k]=s
    for k in reversed(range(n)): v,c=refl[k]; M[k:,:]-=np.outer(v,c*(v@M[k:,:]))
    return M
if __name__=='__main__':
    G=np.linalg.qr(np.random.default_rng(1).normal(size=(256,256)))[0]; M=gate(columns(G,np.full(256,1e-3))); print('largest error %.1e'%abs(M-G).max(),' orthogonal to %.1e'%abs(M@M.T-np.eye(256)).max())
