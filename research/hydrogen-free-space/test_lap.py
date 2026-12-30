import time,sys,jax
f64='32' not in sys.argv
jax.config.update('jax_enable_x64',f64)
import jax.numpy as jnp,numpy as np,wf,lap,folx
ft=jnp.float64 if f64 else jnp.float32
for n in (10,30):
    p=jax.tree.map(lambda a:jnp.asarray(a,ft),wf.init(0))
    p['jas']=jax.tree.map(lambda a:a*(30 if a.ndim==1 else 1),p['jas'])
    R=jnp.asarray(wf.chain(n,1.8) if n>4 else wf.sheet(2,2.4),ft)
    order=np.r_[np.arange(0,n,2),np.arange(1,n,2)];nb=int(sys.argv[-1]) if sys.argv[-1].isdigit() and sys.argv[-1]!="32" else {4:256,10:256,30:32}[n]
    x=(R[order][None]+.5*jax.random.normal(jax.random.PRNGKey(0),(nb,n,3),ft)).reshape(nb,-1)
    g=wf.geometry(p,R)
    F=jax.jit(lambda p,x:lap.value_grad_lap(p,wf.geometry(p,R),x))
    a=F(p,x);jax.block_until_ready(a);t=time.time();a=F(p,x);jax.block_until_ready(a);print(n,'us',(time.time()-t)/nb*1e6)
    y=x[:8];o=jax.jit(jax.vmap(folx.forward_laplacian(lambda y:wf.logpsi(p,g,y)[1])))(y)
    print(' err',*[float(jnp.max(jnp.abs(u[:8]-v)/(1+jnp.abs(v)))) for u,v in zip(a,(o.x,o.jacobian.dense_array,o.laplacian))])
