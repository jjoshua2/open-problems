import sys, itertools, numpy as np; sys.path.insert(0,'/home/user/pair/research/lattice-energy-factor')
import pair, vmc_soft as V, softmode as S
c=pair.dirac(2,2); N=c.N; nb=len(c.bi)
x=np.array([[1 if i in u else -1 for i in range(N)] for u in map(set,itertools.combinations(range(N),N//2))],np.int32)
lg,U,H=V.local(N,c.bi,c.bj,c.J,c.f,x)
# brute force: psi as a vector in the ED basis, operators applied exactly
def det(z): u=np.flatnonzero(z>0); d=np.flatnonzero(z<0); return np.linalg.det(c.f[np.ix_(u,d)])
# plain-basis sign: electrons ordered by up/down slots gives sign of the permutation; take it from the ratio convention instead
h=S.Ham(N,[(i,j,1.) for i,j in zip(c.bi,c.bj)]); import ctypes
st=np.array([sum(1<<i for i in range(N) if z[i]>0) for z in x]); order=np.argsort(st)
psi=np.zeros(h.dim); 
def perm(z):
    o=np.concatenate([np.flatnonzero(z>0),np.flatnonzero(z<0)]); return round(np.linalg.det(np.eye(N)[o]))
hi=st>>(N//2); lo=st&((1<<(N//2))-1); key=np.lexsort((lo,hi)); idx=np.empty(len(st),int); idx[key]=np.arange(len(st))
psi[idx]=[det(z)*perm(z) for z in x]; psi/=np.linalg.norm(psi); w=psi[idx]**2; ok=w>1e-20
Hp=h.mv(psi)
print('E local vs exact',abs((H[ok,0]*psi[idx][ok])-Hp[idx][ok]).max())
for b in range(0,nb,5):
    y=h.bond(c.bi[b],c.bj[b],psi); print(b,abs(U[ok,1+b]*psi[idx][ok]-y[idx][ok]).max(),abs(H[ok,1+b]*psi[idx][ok]-h.mv(y)[idx][ok]).max())
v=np.zeros(N); v[3]=1; y=h.sz(v,psi); print('sz',abs(H[ok,1+nb+3]*psi[idx][ok]-h.mv(y)[idx][ok]).max(),'zero weights',(~ok).sum())
G0=np.einsum('s,si,sj->ij',w[ok],U[ok],U[ok]); G1=np.einsum('s,si,sj->ij',w[ok],U[ok],H[ok])
_,g0,g1=V.sample(N,c.bi,c.bj,c.J,c.f,64,4000,1); m0,e0=g0.mean(0),g0.std(0)/8; m1,e1=g1.mean(0),g1.std(0)/8
A=np.zeros_like(G0,bool); A[:1+nb,:1+nb]=1; A[1+nb:,1+nb:]=1
print('sampling z rms',np.sqrt((((m0-G0)[A]/(e0[A]+1e-12))**2).mean()),np.sqrt((((m1-G1)[A]/(e1[A]+1e-12))**2).mean()))
