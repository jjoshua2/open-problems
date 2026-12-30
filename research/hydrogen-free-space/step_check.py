import sys, pickle, jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, numpy as np, wf, lap, time
from jax.flatten_util import ravel_pytree
ck,Rv,npz,ns=sys.argv[1],float(sys.argv[2]),sys.argv[3],int(sys.argv[4]); n=30; t0=time.time()
P=pickle.load(open(ck,"rb"))["p"]; cast=lambda t: jax.tree.map(lambda v: jnp.asarray(v,t),P); p=cast(jnp.float32); fl,un=ravel_pytree(p); R=jnp.asarray(wf.chain(n,Rv),jnp.float32)
d=np.load(npz); x=jnp.asarray(d["x"][:ns],jnp.float32)
G=lambda un_,R_: jax.grad(lambda q,z: (lambda u: wf.logpsi(u,wf.geometry(u,R_),z)[1])(un_(q)))
O=jax.jit(lambda x: jax.lax.map(jax.vmap(lambda z: G(un,R)(fl,z)),x.reshape(-1,16,3*n)).reshape(len(x),-1))(x)
pd=cast(jnp.float64); fd,ud=ravel_pytree(pd); Od=jax.jit(lambda x: jax.vmap(lambda z: G(ud,R.astype(float))(fd,z))(x))(x[:16].astype(float))
O=np.asarray(O,float); Od=np.asarray(Od); print("gradient, single against double precision: relative error per sample",(np.linalg.norm(O[:16]-Od,axis=1)/np.linalg.norm(Od,axis=1)).max())
names=[jax.tree_util.keystr(k) for k,_ in jax.tree_util.tree_leaves_with_path(P)]; sz=np.cumsum([0]+[v.size for v in jax.tree.leaves(P)]); Oc=O-O.mean(0)
v=np.array([ (Oc[:,sz[i]:sz[i+1]]**2).sum(1).mean() for i in range(len(names))]); print("share of the gradient's variance:",", ".join(f"{names[i]} {v[i]/v.sum():.2f}" for i in np.argsort(-v)[:6]))
@jax.jit
def ev(fl,x):
    p=un(fl); g=wf.geometry(p,R)
    def one(y):
        l0,gr,l=lap.value_grad_lap(p,g,y); return -.5*l-.5*jnp.sum(gr*gr,-1)+jax.vmap(lambda q: wf.potential(q,R))(y)
    s,l=jax.lax.map(jax.vmap(lambda z: wf.logpsi(p,g,z)),x.reshape(-1,16,3*n)); return jax.lax.map(one,x.reshape(-1,16,3*n)).ravel(),l.ravel(),s.ravel()
e,l0,s0=map(np.asarray,ev(fl,x)); med=np.median(e); mad=np.abs(e-med).mean(); ec=np.clip(e,med-5*mad,med+5*mad); row=np.linalg.norm(Oc,axis=1); Oc=Oc*np.minimum(1,4*np.median(row)/row)[:,None]
A=np.arange(ns//2); B=np.arange(ns//2,ns); na=len(A); gv=(Oc[A]**2).mean(0)
def go(name,sc,damps):
    Q=Oc/sc; Q=Q-Q[A].mean(0); T=Q[A]@Q[A].T/na
    for dr in damps:
        damp=dr*np.trace(T)/na; y=np.linalg.solve(T+damp*np.eye(na),-(ec[A]-ec[A].mean()))/na; dl=(Q[A].T@y)/sc; pr=Oc@dl
        for size in (.05,.15):
            a=size/pr[B].std(); e1,l1,s1=map(np.asarray,ev(fl+jnp.asarray(a*dl,jnp.float32),x[B])); ch=l1-l0[B]; ch=ch-np.median(ch); w=np.exp(2*np.clip(ch,-3,3)); w/=w.sum(); c1=np.clip(e1,np.median(e1)-5*mad,np.median(e1)+5*mad); m=w@c1
            print("%8s damp/mean %.0e size %.2f (share of step %.2f) corr %.2f flips %d gain on unseen %.2f mHa/atom sd %.3f -> %.3f |dw| %.3f"%(name,dr,size,a,np.corrcoef(np.clip(ch,-1,1),pr[B])[0,1],(s1!=s0[B]).sum(),(m-ec[B].mean())/n*1e3,ec[B].std(),np.sqrt(w@(c1-m)**2),a*np.linalg.norm(dl)),flush=True)
go("plain",np.ones(Oc.shape[1]),(1e-5,1e-3))
go("scaled",np.sqrt(gv+(.1**2)*gv.mean()),(1e-4,1e-3,1e-2))
leaf=np.concatenate([np.full(sz[i+1]-sz[i],np.sqrt(gv[sz[i]:sz[i+1]].mean())) for i in range(len(names))]); go("leaf",leaf,(1e-3,1e-2))
print("%.0fs"%(time.time()-t0))
