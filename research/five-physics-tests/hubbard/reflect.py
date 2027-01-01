"""Accelerate the 14-site open chain via its strictly positive ground vector."""
import numpy as np,scipy.sparse as sp,time
from scipy.sparse.linalg import eigsh
t0=time.process_time()
L=14
f=np.arange(1<<L,dtype=np.int32);f=f[np.bitwise_count(f)==L//2]
d=len(f)
rev=np.searchsorted(f,[int(format(w,'014b')[::-1],2) for w in f]).astype(np.int32)
n=d*d
# Canonicalize under spatial reflection, species swap and particle-hole on both species.
x=np.arange(n,dtype=np.int32).reshape(d,d)
y=np.minimum(x,x.T);y=np.minimum(y,y[::-1,::-1])
y=np.minimum(y,y[np.ix_(rev,rev)]).ravel()
rep,ix,mult=np.unique(y,return_inverse=True,return_counts=True);del x,y
ix=ix.astype(np.int32)
print('open',L,n,len(rep),flush=True)
u,v=rep//d,rep%d
D=np.bitwise_count(f[u]&f[v])
assert np.all(D[ix].reshape(d,d)==np.bitwise_count(f[:,None]&f[None,:]))
K=sp.csr_matrix((len(rep),)*2)
for a,b,stride in ((u,v,d),(v,u,1)):
    for j in range(L-1):
        mask=3<<j
        row=np.flatnonzero(np.bitwise_count(f[a]&mask)==1)
        dest=np.searchsorted(f,f[a[row]]^mask)
        col=ix[rep[row]+stride*(dest-a[row])]
        K+=sp.csr_matrix((-np.sqrt(mult[row]/mult[col]),(row,col)),shape=K.shape)
assert abs(K-K.T).max()<1e-12
def solve():
    P=D==0
    z=np.random.default_rng(445)
    w=z.random(len(rep))
    for U in (0,2,4,8,12):
        # Generalized symmetric scaling using a positive diagonal shift near energy
        A=K+sp.diags(U*D)
        # congruence Rayleigh iteration. Initial solve on unscaled matrix for U=0
        if U==0:
            e,w=eigsh(A,k=1,which='SA',v0=w,ncv=20,tol=1e-11);w=w.ravel()
        else:
            shift=E
            for _ in range(7):
                scale=1/np.sqrt(-shift + U*D.astype(float))
                C=sp.diags(scale)
                B=C@K@C
                eig,g=eigsh(B,k=1,which='SA',v0=w/scale,ncv=18,tol=1e-11)
                w=scale*g.ravel();w/=np.linalg.norm(w)
                shift=w@(A@w)
                if np.linalg.norm(A@w-shift*w)<1e-8:break
        E=w@(A@w);res=np.linalg.norm(A@w-E*w)
        p=w[P]@w[P];b=K@w;kin=w@b;cross=2*w[P]@b[P]
        loc=2*((D**2*w)@b-(D*w)@(K@(D*w)))
        err=abs(loc-2*((D%2)*w)@(K@((1-D%2)*w)))
        print(U,'E',E,'K',kin,'p0',p,'D/site',(D*w)@w/L,'cross',cross/kin,'local',loc/kin,'resid',res,'err',max(err,abs(cross-2*E*p)),'cpu',time.process_time()-t0,flush=True)
        if U==0:assert abs(E+4*sum(np.cos(np.pi*np.arange(1,8)/15)))<1e-8
        assert res<2e-8 and err<1e-7 and abs(cross-2*E*p)<1e-7
solve()
