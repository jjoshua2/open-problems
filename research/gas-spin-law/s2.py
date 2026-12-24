"""<S^2> from all up-down swaps: S^2 = m - sum psi(swap)/psi. Zero for a singlet. All m*m swaps per configuration."""
import sys,glob,numpy as np,core,jax,jax.numpy as jnp
name=sys.argv[1];per=int(sys.argv[2])
z=np.load(glob.glob(f'banks/{name}*.npz')[0]);inst,f,par=core.load(name);X=z['x'].astype(float);B,T,n,d=X.shape;m=n//2;rs=float(inst['params']['rs'])
rng=np.random.default_rng(0);x=X[rng.choice(B,per,replace=per>B),rng.integers(0,T,per)]
I,J=[a.ravel() for a in np.meshgrid(np.arange(m),np.arange(m,n),indexing='ij')]
@jax.jit
def g(x):
    y=jnp.repeat(x[None],len(I),0);r=jnp.arange(len(I));y=y.at[r,I].set(x[J]).at[r,J].set(x[I])
    s0,l0=f(par,(x*rs).reshape(1,-1));s,l=f(par,(y*rs).reshape(len(I),-1));return m-jnp.sum(s*s0[0]*jnp.exp(l-l0[0]))
v=np.array([float(g(a)) for a in x])
print(f'{name} <S^2> = {v.mean():.2f} +- {v.std()/per**.5:.2f}  median {np.median(v):.2f}  (0 singlet, {m} random spins)',flush=True)
