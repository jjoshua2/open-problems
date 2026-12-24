import sys,time,numpy as np,core,jax,jax.numpy as jnp
name=sys.argv[1]; inst,f,par=core.load(name); n=inst['n_sites']; rs=float(inst['params']['rs'])
rng=np.random.default_rng(0); x=core.start(inst,64,rng,False)
g=jax.jit(lambda y:f(par,(y*rs).reshape(len(y),-1)))
t=time.time(); s,l=g(x); l.block_until_ready(); print('compile+eval',time.time()-t, np.asarray(l)[:3])
for B in (64,):
  t=time.time()
  for k in range(3): s,l=g(x[:B]); l.block_until_ready()
  print('B',B,'per batch',(time.time()-t)/3)
