from common import *

NC = 3 * N

def make_eval(apply, rs, L, chunk=16):
    """evaluate(params, X, chunk) -> dict E, T_lap, T_grad (verifier's 1/2|grad log psi|^2), V, lp, sign, gnorm.
    Laplacian by batched Hessian-vector products of reverse-mode gradients (no fwdlap, no dense Hessian)."""
    cell = C.make_cell(3, "sc", 33, 33, float(rs))
    ew = C.Ewald.build(cell.A)
    pot = jax.jit(jax.vmap(ew.energy_fn(N)))
    lp_fn = jax.jit(apply)
    eye = jnp.eye(NC)

    def parts(params):
        def f(x):
            return apply(params, x[None])[1][0]
        g = jax.grad(f)
        def one(x):
            gx, hvp = jax.linearize(g, x)
            H = jax.vmap(hvp)(eye)
            lap = jnp.trace(H)
            return -0.5 * (lap + jnp.sum(gx ** 2)), 0.5 * jnp.sum(gx ** 2)
        return one

    cache = {}
    def get(params):
        key = id(params)
        if key not in cache:
            cache[key] = jax.jit(jax.vmap(parts(params), in_axes=0))
        return cache[key]

    def evaluate(params, X, chunk=chunk):
        X = np.asarray(X, float)
        fn = get(params)
        TL, TG, LP, S = [], [], [], []
        for c0 in range(0, len(X), chunk):
            Xc = X[c0:c0 + chunk]
            pad = chunk - len(Xc)
            if pad:
                Xc = np.concatenate([Xc, np.repeat(Xc[:1], pad, 0)])
            tl, tg = fn(Xc)
            s, l = lp_fn(params, Xc)
            TL.append(np.asarray(tl)[:chunk - pad]); TG.append(np.asarray(tg)[:chunk - pad])
            LP.append(np.asarray(l)[:chunk - pad]); S.append(np.asarray(s)[:chunk - pad])
        TL = np.concatenate(TL); TG = np.concatenate(TG)
        V = np.asarray(pot(X))
        return dict(E=TL + V, T_lap=TL, T_grad=TG, V=V, lp=np.concatenate(LP), sign=np.concatenate(S))
    return evaluate
