"""Consistency of the engine, the closed forms in JAX and automatic differentiation, for any closed-shell cell.

NE=21 NU=21 python test_cells.py        env NE, NU (electrons with spin up), RS
"""

import jax
import jax.numpy as jnp
import numpy as np

import cheap
import fn
import jstate as js
import newton as nw
import smooth

SIZE = dict(u=0.3, ur=0.05, h=0.1, p=0.05, ps=0.02, fg=0.3, fv=0.3, ft=0.3, fs=0.01, f0=0.5, orb=0.05, flow=0.01)


def largest(a, b):
    return float(np.abs(np.asarray(a) - np.asarray(b)).max())


def laplacian(f, y):
    """trace of the second derivatives, one direction at a time to save memory"""
    second = lambda e: jnp.vdot(e, jax.jvp(jax.grad(f), (y,), (e,))[1])
    return jax.lax.map(second, jnp.eye(len(y))).sum()


if __name__ == "__main__":
    N, C = nw.N, nw.C
    rng = np.random.default_rng(3)
    P = {k: rng.normal(size=np.shape(v)) * SIZE[k] for k, v in {**js.init(), "p": np.zeros(8), "ps": np.zeros(8)}.items()}
    F = {k: rng.normal(size=np.shape(js.init()[k])) * SIZE[k] for k in nw.OWN}
    s = smooth.engine(P, nw.RS)
    x = s.vmc(fn.start(12, 1), 1, 300, 1, 1, nw.STEP)[0][:, 0]
    X = jnp.asarray(x.reshape(-1, N, 2))

    log = lambda y: js.value(C, P, y.reshape(N, 2))
    o = jax.vmap(lambda y: js.local(C, P, y))(X)
    print(f"{N} electrons, {fn.U} up, rs {nw.RS:g}")
    print(
        "gradient against autodiff      %.1e" % largest(jax.vmap(jax.grad(log))(x), np.reshape(o["grad"], (-1, 2 * N)))
    )
    print(
        "Laplacian against autodiff     %.1e"
        % largest(jax.lax.map(lambda y: laplacian(log, y), jnp.asarray(x)), o["lap"])
    )
    e, g = s.ev(x)
    print("engine: gradient               %.1e" % largest(g, np.reshape(o["grad"], (-1, 2 * N))))
    print("engine: local energy, uHa      %.1e" % largest(e[:, 4], o["E"]))
    shift = e[:, 0] - np.asarray(o["val"])
    print(
        "engine: log psi, signs         %.1e" % largest(shift, shift[0]), len(set(e[:, 1] * np.asarray(o["sign"]))) == 1
    )
    fast = s.fval(x)
    print("engine: fast log psi, signs    %.1e" % largest(fast[:, 0], e[:, 0]), bool((fast[:, 1] == e[:, 1]).all()))
    q = jax.vmap(lambda y: cheap.forces(C, P, F, y, True, True))(X)
    full = jax.vmap(lambda y: js.local(C, nw.whole(P, F), y))(X)
    print(
        "factor: local energy of phi    %.1e" % largest(q["E"], full["E"]),
        "gradient %.1e" % largest(q["grad"], full["grad"]),
    )
    par = cheap.pack(C, P, F)
    c, g = fn.cheap_pass(s, par, x)
    print(
        "engine: local energy of phi    %.1e" % largest(c[:, 0], q["E"]),
        "gradient %.1e" % largest(g, np.reshape(q["grad"], (-1, 2 * N))),
    )
    D, T0 = nw.dressing(c[None, :, 0], np.full((1, 1), N / 5), c[None, :, 3], 0.0)
    D[4] = D[1] / 4
    v = jnp.asarray(nw.settings(D, T0))
    u = jax.lax.map(lambda y: nw.A(P, F, v, y), X)
    o = fn.mover_energy(s, par, D[2], [nw.form(D, T0)], x, 0)
    print("engine: log of the factor      %.1e" % largest(o[:, 3] - o[:, 0], -D[0] * u))
    D[0] *= 1e-3 / np.abs(o[:, 3] - o[:, 0]).max()  # random parameters: a weak factor keeps the local energy tame
    exact, probes = (nw.energy(P, F, D, T0, x, classes)[1] - o[:, 2] for classes in (0, N))
    print("local energy from probes       %.1e of %.1e" % (largest(exact, probes), largest(exact, 0)))
