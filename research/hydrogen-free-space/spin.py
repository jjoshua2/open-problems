"""<S^2> = N/2 - < sum_{i up, j down} psi(i and j exchanged)/psi >: zero for a singlet."""
import sys, pickle, jax, jax.numpy as jnp, numpy as np, wf, swap, time
ck,n,W=sys.argv[1],int(sys.argv[2]),int(sys.argv[4]); S=pickle.load(open(ck,"rb")); p=jax.tree.map(lambda v: jnp.asarray(v,jnp.float32),S["p"]); nu=n//2
I,J=map(np.ravel,np.meshgrid(np.arange(nu),np.arange(nu,n),indexing="ij")); perm=np.tile(np.arange(n),(len(I),1)); perm[np.arange(len(I)),I]=J; perm[np.arange(len(I)),J]=I
@jax.jit
def run(R,x,key,step,nm):
    g=wf.geometry(p,R); f=jax.vmap(lambda z: wf.logpsi(p,g,z)[1]); r0=R[1,2]-R[0,2]
    def body(i,s):
        x,lp,key,a=s; key,k1,k2,k3=jax.random.split(key,4); x,lp,u=swap.step(f,n,r0,x,lp,k1,step,False)
        x,lp=jax.lax.cond(i%2==0,lambda z: swap.step(f,n,r0,*z,k2,step,True)[:2],lambda z: swap.outer(f,n,*z,k3)[:2],(x,lp)); return x,lp,key,a+u
    x,_,key,a=jax.lax.fori_loop(0,nm,body,(x,f(x),key,0.)); return x,key,a/nm
@jax.jit
def s2(R,x):
    g=wf.geometry(p,R)
    def one(y):
        s0,l0=wf.logpsi(p,g,y); r=y.reshape(n,3); s,l=jax.vmap(lambda q: wf.logpsi(p,g,r[q].ravel()))(jnp.asarray(perm)); return nu-jnp.sum(s*s0*jnp.exp(l-l0))
    return jax.lax.map(one,x)
for Rv in [float(r) for r in sys.argv[3].split(",")]:
    t0=time.time(); at=wf.chain(n,Rv); R=jnp.asarray(at,jnp.float32); rng=np.random.default_rng(1); o=np.r_[0:n:2,1:n:2]
    st=.1; key=jax.random.PRNGKey(4); stored=S.get("x") is not None and S["n"]==n and Rv in np.round(S["R"],2)
    x=jnp.asarray(np.resize(np.asarray(S["x"][list(np.round(S["R"],2)).index(Rv)]),(W,3*n)) if stored else (at[o][None]+.4*rng.normal(size=(W,n,3))).reshape(W,-1),jnp.float32)
    for b in range(6 if stored else 24): x,key,a=run(R,x,key,st,50); st*=float(np.exp(.5*(a-.5)))
    v=[]
    for b in range(3): x,key,a=run(R,x,key,st,40); v.append(np.asarray(s2(R,x),float))
    v=np.array(v).mean(0); q=np.clip(v,*np.percentile(v,[1,99])); print(f"{ck} N {n} R {Rv} S^2 {v.mean():.3f} +- {v.std()/W**.5:.3f}  (trimmed {q.mean():.3f})  {time.time()-t0:.0f}s",flush=True)
