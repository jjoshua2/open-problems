import numpy as np, jax, jax.numpy as jnp, time, bcc27 as b
C = b.Cell(30.); P = b.init(C)
rng = np.random.default_rng(3)
x = rng.random((27, 3)) @ C.A
# cusp: move electron 1 away from electron 0 along a direction
d0 = x[1] - x[0]
U = lambda xx: float(b.logU(C, P, jnp.asarray(xx)).real)
for eps in [1e-3, 1e-4]:
    dirn = np.array([0.3, -0.5, 0.81]); dirn /= np.linalg.norm(dirn)
    xa = x.copy(); xa[1] = x[0] + 1e-6 * dirn
    xb = x.copy(); xb[1] = x[0] + (1e-6 + eps) * dirn
    print('cusp slope per rs-unit', (U(xb) - U(xa)) / eps, 'expected rs/4 =', C.rs / 4, ' U near', U(xa), 'U farther', U(xb))
loc = b.make_local(C)
t=time.time(); E, lp = loc(P, jnp.asarray(x.reshape(-1))); print('E', E, 'time first', time.time()-t)
lj = jax.jit(loc); t=time.time(); E = lj(P, jnp.asarray(x.reshape(-1)))[0]; print('jit', time.time()-t)
t=time.time(); E2 = lj(P, jnp.asarray(x.reshape(-1)))[0]; print('E', E2, 'second', time.time()-t)
# periodicity
sh = C.A[0]
xp = x.copy(); xp[5] += sh
print('periodic diff', abs(complex(b.logpsi(C, P, jnp.asarray(xp))) - complex(b.logpsi(C, P, jnp.asarray(x)))))
