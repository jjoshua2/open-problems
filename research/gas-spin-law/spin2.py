"""<S^2> and exact swap log ratios of a packaged state on its own samples."""
import sys,glob,numpy as np,core,spins as S,jax,jax.numpy as jnp,time
name=sys.argv[1];nc=int(sys.argv[2]) if len(sys.argv)>2 else 256;ns=int(sys.argv[3]) if len(sys.argv)>3 else 48
z=np.load(glob.glob(f'banks/{name}*.npz')[0]);inst,f,par=core.load(name);X=z['x'].astype(float);B,T,n,d=X.shape;m=n//2;rs=float(inst['params']['rs'])
rng=np.random.default_rng(5);pick=np.linspace(0,T-1,max(1,nc//B)).astype(int);x=X[:,pick].reshape(-1,n,d)
C=core.cell(inst);P=S.orb(x,S.kset(C,m))
g=jax.jit(lambda y:f(par,(y*rs).reshape(len(y),-1)))
s0,l0=map(np.asarray,g(x));I=rng.integers(0,m,(len(x),ns));J=m+rng.integers(0,m,(len(x),ns))
R=[];sg=[]
for t in range(ns):
    y=x.copy();r=np.arange(len(x));y[r,I[:,t]]=x[r,J[:,t]];y[r,J[:,t]]=x[r,I[:,t]]
    s,l=map(np.asarray,g(y));R.append(2*(l-l0));sg.append(s*s0)
R=np.stack(R,1);sg=np.stack(sg,1);F=np.array([S.allswaps(p,m)[i,j-m] for p,i,j in zip(P,I,J)])
rat=sg*np.exp(R/2)                       # psi(swap)/psi, labels exchanged between the spin blocks
s2=m-m*m*rat.mean(1);c=s2.reshape(B,-1).mean(1)
print(f'{name} <S^2>={c.mean():.3f}+-{c.std()/B**.5:.3f}  random spins would give {n/2*1.0:.1f}; swap accept {np.minimum(1,np.exp(R)).mean():.3f} free {np.minimum(1,np.exp(F)).mean():.3f}; same sign as free n/a',flush=True)
D=C;v=x[np.arange(len(x))[:,None],I]-x[np.arange(len(x))[:,None],J];fr=v@np.linalg.inv(C);v=(fr-np.round(fr))@C
np.savez(f'out/{name}_swap.npz',R=R,F=F,sg=sg,I=I,J=J,r=np.linalg.norm(v,axis=-1),x=x)
