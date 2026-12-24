import os, sys, time, numpy as np, resource
sys.path.insert(0, '.'); import pol7b as p, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree
C = p.Cell(10.); z = np.load('ck/cij37.npz')
ci = p.make_ci(z['Kwaves'], z['D'])
P = {k: jnp.asarray(z[k], float) for k in p.init(np.ones(37))}
th, unravel = ravel_pytree(P)
loc = p.make_local(C, ci)
n = int(sys.argv[1])
E_b = jax.jit(jax.vmap(lambda th, x: loc(unravel(th), x)[0].real, (None, 0)))
O_b = jax.jit(jax.vmap(jax.grad(lambda th, x: p.logpsi(C, unravel(th), x.reshape(7, 3), ci).real), (None, 0)))
x = np.random.default_rng(0).random((n, 21)) * C.L
t=time.time(); E = E_b(th, x).block_until_ready(); print('E', n, time.time()-t, 'rss MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, flush=True)
t=time.time(); O = O_b(th, x).block_until_ready(); print('O', n, time.time()-t, O.shape, 'rss MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, flush=True)
