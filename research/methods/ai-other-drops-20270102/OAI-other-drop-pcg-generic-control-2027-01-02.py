import numpy as np
from scipy.linalg import eigh
rng=np.random.default_rng(2101);n,r=16,6;dims=[10,9,8,7];q=3200;lam=.05
# Deliberately nonorthogonal, fixed generic local factors and SPD kernel.
Fs=[rng.normal(size=(d,r))+.4*np.arange(1,r+1)[None,:] for d in dims]
K0=rng.normal(size=(n,n));K=K0@K0.T/n+.2*np.eye(n)
idx=np.column_stack([rng.integers(n,size=q)]+[rng.integers(d,size=q) for d in dims])
Z=np.ones((q,r))
for j,f in enumerate(Fs):Z*=f[idx[:,j+1]]
i=idx[:,0];X=rng.normal(size=(n,r));t=np.einsum('ij,ij->i',(K@X)[i],Z)+.001*rng.normal(size=q)
def scatter(s):
 G=np.zeros((n,r));np.add.at(G,i,s[:,None]*Z);return G
def A(x):
 x=x.reshape((n,r),order='F');u=K@x;s=np.einsum('ij,ij->i',u[i],Z);return (K@scatter(s)+lam*u).reshape(-1,order='F')
b=(K@scatter(t)).reshape(-1,order='F');Gamma=np.ones((r,r))
for f in Fs:Gamma*=f.T@f
rho=q/(n*np.prod(dims));e,U=eigh(K);g,V=eigh(Gamma)
den=rho*e[:,None]**2*g[None,:]+lam*e[:,None]
def P(x):
 z=U.T@x.reshape((n,r),order='F')@V;return (U@(z/den)@V.T).reshape(-1,order='F')
# Independent dense normal matrix, generic only.
M=np.array([np.kron(Z[k],K[i[k]]) for k in range(q)]);D=M.T@M+lam*np.kron(np.eye(r),K)
v=rng.normal(size=n*r);err=np.linalg.norm(A(v)-D@v)/np.linalg.norm(D@v)
def cg(pre):
 x=np.zeros_like(b);r0=b.copy();z=pre(r0);p=z.copy();rz=r0@z
 for it in range(1,1201):
  ap=A(p);a=rz/(p@ap);x+=a*p;r0-=a*ap
  if np.linalg.norm(b-A(x))/np.linalg.norm(b)<=1e-10:return it,x,np.linalg.norm(b-A(x))/np.linalg.norm(b)
  z=pre(r0);rn=r0@z;p=z+(rn/rz)*p;rz=rn
 return it,x,np.linalg.norm(b-A(x))/np.linalg.norm(b)
it,u,ru=cg(lambda x:x);jt,w,rw=cg(P);dense=np.linalg.solve(D,b);print('shape',n,r,q,'full entries',n*np.prod(dims),'matrix-free relerr',err,'plain',it,ru,'pcg',jt,rw,'solution relerr',np.linalg.norm(w-dense)/np.linalg.norm(dense),'plain solve relerr',np.linalg.norm(u-dense)/np.linalg.norm(dense))
# clustered-mask adverse control (not iid uniform), should not claim same gain.
idx[:,0]=rng.integers(2,size=q);i=idx[:,0]
Z=np.ones((q,r))
for j,f in enumerate(Fs): Z*=f[idx[:,j+1]]
t=np.einsum('ij,ij->i',(K@X)[i],Z)+.001*rng.normal(size=q);b=(K@scatter(t)).reshape(-1,order='F')
it,u,ru=cg(lambda x:x);jt,w,rw=cg(P);print('clustered mask plain/pcg',it,jt,'residuals',ru,rw)
