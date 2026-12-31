"""A one-site translation-invariant matrix product state for the J1-J2 chain, by gradient descent on a 96-site ring.
usage: python3 state.py J2 D [D...]     writes state_J2_D.npz.  It only guides the proof: any state gives a valid bound."""
import sys; import jax, jax.numpy as jnp, numpy as np
jax.config.update('jax_enable_x64',True)
from scipy.optimize import minimize
def charges(name): # doubled charges
    return {4:[0,0,1,-1],6:[0,2,-2,0,1,-1][:4]+[1,-1],8:[0,0,2,-2,1,-1,1,-1],10:[0,0,2,-2,1,-1,1,-1,3,-3],12:[0,0,0,2,-2,2,-2][:6]+[1,-1,1,-1,3,-3],16:[0,0,0,2,-2,2,-2,0]+[1,-1,1,-1,3,-3,1,-1]}[name]
def find(D,J2,N=96,tries=4,seed=0):
    q=np.array(charges(D)); D=len(q)
    mask=np.stack([(q[None]-q[:,None]==s) for s in(1,-1)]).astype(float)
    P=np.zeros((4,4)); 
    S=np.zeros((2,2,2,2)) # S.S  <ab|ss|cd>
    for a in range(2):
        for b in range(2):
            S[a,b,a,b]-=.25; S[a,b,b,a]+=.5
    I=np.eye(2); h=np.einsum('abde,cf->abcdef',S,I)+J2*np.einsum('acdf,be->abcdef',S,I)
    idx=np.nonzero(mask)
    def en(x):
        A=jnp.zeros((2,D,D)).at[idx].set(x)
        T=jnp.einsum('sab,scd->acbd',A,A).reshape(D*D,D*D)
        T=T/jnp.linalg.norm(T)
        def pw(M,n):
            R=None; 
            while n:
                if n&1: R=M if R is None else R@M
                n>>=1; M=M@M if n else M
            return R
        c=jnp.linalg.norm(jnp.einsum('sab,scd->acbd',A,A))
        B=jnp.einsum('sab,tbc,ucd->stuad',A,A,A)
        H=jnp.einsum('stuad,stuvwx,vwxef->aedf',B,h,B).reshape(D*D,D*D)/c**3
        R=pw(T,N-3)
        return jnp.sum(R*H.T)/jnp.sum(R*(T@T@T).T)
    vg=jax.jit(jax.value_and_grad(en)); best=None; r=np.random.default_rng(seed)
    for t in range(tries):
        o=minimize(lambda x:[np.asarray(z,float) for z in vg(x)],r.normal(size=len(idx[0])),jac=True,method='L-BFGS-B',options=dict(maxiter=3000,maxcor=30,ftol=1e-13,gtol=1e-9))
        if np.isfinite(o.fun) and (best is None or o.fun<best[0]): best=(o.fun,o.x)
    A=np.zeros((2,D,D)); A[idx]=best[1]; return best[0],A,q
if __name__=='__main__':
    for D in map(int,sys.argv[2:]):
        e,A,q=find(D,float(sys.argv[1])); print(D,e,flush=True); np.savez(f'state_{sys.argv[1]}_{D}.npz',A=A,q=q,e=e)
