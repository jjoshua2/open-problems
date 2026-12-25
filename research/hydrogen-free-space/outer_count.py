"""Electrons farther than d from the axis of the chain, per chain, from fresh samples with long moves."""
import sys, pickle, jax, jax.numpy as jnp, numpy as np, wf, swap
ck,n,W=sys.argv[1],int(sys.argv[2]),256; S=pickle.load(open(ck,"rb")); p=jax.tree.map(lambda v: jnp.asarray(v,jnp.float32),S["p"])
@jax.jit
def run(R,x,key,step,nm):
    g=wf.geometry(p,R); f=jax.vmap(lambda z: wf.logpsi(p,g,z)[1])
    def body(i,s):
        x,lp,key,a=s; key,k1,k2,k3=jax.random.split(key,4); x,lp,u=swap.step(f,n,R[1,2]-R[0,2],x,lp,k1,step,False); x,lp,_=swap.outer(f,n,x,lp,k3); return x,lp,key,a+u
    x,_,key,a=jax.lax.fori_loop(0,nm,body,(x,f(x),key,0.)); return x,key,a/nm
for Rv in [float(r) for r in sys.argv[3].split(",")]:
    at=wf.chain(n,Rv); R=jnp.asarray(at,jnp.float32); rng=np.random.default_rng(3); o=np.r_[0:n:2,1:n:2]; key=jax.random.PRNGKey(8); st=.1
    if S.get("x") is not None and S["n"]==n and Rv in np.round(S["R"],2): xs=np.asarray(S["x"][list(np.round(S["R"],2)).index(Rv)]); x=jnp.asarray(xs[rng.integers(0,len(xs),W)],jnp.float32); B=6
    else: x=jnp.asarray((at[o][None]+.4*rng.normal(size=(W,n,3))).reshape(W,-1),jnp.float32); B=16
    for b in range(B): x,key,a=run(R,x,key,st,50); st*=float(np.exp(.5*(a-.5)))
    c=[]
    for b in range(6):
        x,key,a=run(R,x,key,st,50); r=np.sqrt((np.asarray(x).reshape(W,n,3)[...,:2]**2).sum(-1)); c.append([(r>3).sum(1),(r>4).sum(1)])
    c=np.array(c,float).mean(0); print("N %d R %.1f electrons beyond 3 bohr %.3f(%.3f), beyond 4 bohr %.3f(%.3f); per atom beyond 4: %.4f"%(n,Rv,c[0].mean(),c[0].std()/W**.5,c[1].mean(),c[1].std()/W**.5,c[1].mean()/n),flush=True)
