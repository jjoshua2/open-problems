"""Half filling, S_z=0. Basis sorted by spin then site."""
import numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import eigsh,LinearOperator
import sys,time
L=int(sys.argv[1]);bc=sys.argv[2];start=time.process_time()
if (L,bc)==(14,"O"):
    import reflect
    sys.exit(0)
f=np.arange(2**L,dtype=np.int32);f=f[np.bitwise_count(f)==L//2];d=len(f)
idx={int(w):i for i,w in enumerate(f)}
bonds=[(i,i+1) for i in range(L-1)]+([(0,L-1)] if bc=='P' else [])
h=np.zeros((L,L));T=sp.lil_matrix((d,d))
for i,j in bonds:
    h[i,j]=h[j,i]=-1
    mask=2**i+2**j
    for r,w in enumerate(f):
        if (int(w)&mask).bit_count()==1:
            T[r,idx[int(w)^mask]]= -1 if j==i+1 else (-1)**(L//2)
T=T.tocsr()
assert (T-T.T).nnz==0
D=np.bitwise_count(f[:,None]&f[None,:]).ravel();P=D==0
def kin(v):
    x=v.reshape(d,d)
    return (T@x+(T@x.T).T).ravel()
def mv(v):return kin(v)+U*(D*v)
A=LinearOperator((d*d,d*d),matvec=mv,dtype=float)
print('L',L,bc,'dimension',d*d,flush=True)
ev,B=np.linalg.eigh(h)
v=np.random.default_rng(381).normal(size=d*d)/d
for U in [0,2,4,8,12]:
    if U==0:
        if abs(ev[L//2])<1e-8:
            print('0 skipped degenerate free shell',flush=True);continue
        b=np.array([np.linalg.det(B[[j for j in range(L) if w>>j&1],:L//2]) for w in f])
        v=np.outer(b,b).ravel();E=v@mv(v)
    else:
        v=v+0.002*np.random.default_rng(490+U).normal(size=d*d)/d
        e,v=eigsh(A,k=1,which='SA',v0=v,tol=1e-11,ncv=14,maxiter=700)
        v=v.ravel();E=e[0]
    res=np.linalg.norm(mv(v)-E*v)
    Kv=kin(v);K=v@Kv;p=v[P]@v[P]
    dbl=v@(D*v);cross=2*v[P]@Kv[P]
    loc=2*((D**2*v)@Kv-(D*v)@kin(D*v))
    # Independent split by even/odd total D. Each hop changes D by 0 or +/-1.
    odd=(D%2)*v
    alt=2*odd@kin(v-odd)
    print(U,'E',E,'K',K,'p0',p,'D/site',dbl/L,'cross',cross/K,'local',loc/K,'resid',res,'err',max(abs(cross-2*E*p),abs(loc-alt)),'cpu',time.process_time()-start,flush=True)
    assert max(abs(np.linalg.norm(v)-1),res,abs(E-K-U*dbl),abs(alt-loc),abs(cross-2*E*p))<2e-8
    if U==4 and (L,bc) in [(4,'O'),(10,'P')]:
        assert abs(cross/K-(.802342837819 if L==4 else .337845586))<1e-6
    del Kv,odd
