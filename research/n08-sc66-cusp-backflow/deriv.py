from energy import *
# parameter vector theta (36): u_par(8) u_anti(8) eta_par(8) eta_anti(8) p(4); c3 etc. fixed
KEYS36 = ("u_par", "u_anti", "eta_par", "eta_anti", "p")
def pack(p):
    return np.concatenate([np.asarray(p[k], float) for k in KEYS36])
def unpack(theta, template):
    q = copy_params(template); o = 0
    for k in KEYS36:
        n = len(q[k]); q[k] = np.asarray(theta[o:o + n], float); o += n
    return q
def make_derivs(apply, template):
    fixed = {k: jnp.asarray(v) for k, v in template.items() if k not in KEYS36}
    sizes = [len(template[k]) for k in KEYS36]
    offs = np.cumsum([0] + sizes)
    def lp_theta(theta, x):
        p = dict(fixed)
        for i, k in enumerate(KEYS36):
            p[k] = theta[offs[i]:offs[i + 1]]
        return apply(p, x[None])[1][0]
    g = jax.jit(jax.vmap(jax.grad(lp_theta, argnums=0), in_axes=(None, 0)))
    return g
