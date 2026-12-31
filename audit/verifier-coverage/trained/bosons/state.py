"""Bose-Hubbard on an L x L ring torus: log psi = sum_i a[n_i] + binding of holes and doublons + density pairs,
n <= 5."""
import jax.numpy as jnp
import numpy as np
TOP, SHELLS = 5, 4

def shells(L):
    d = np.minimum(np.arange(L), L - np.arange(L))
    r2 = (d[:, None] ** 2 + d[None] ** 2)
    out = []
    for v in np.unique(r2)[1:SHELLS + 1]:
        out.append([(int(a), int(b)) for a, b in zip(*np.nonzero(r2 == v))])
    return out

def features_fn(L):
    sh, T = shells(L), TOP + 1
    def f(n):                                   # (B, L*L) -> (B, features)
        g = n.reshape(-1, L, L)
        around = lambda q, s: sum(jnp.roll(q.astype(jnp.float64), ab, (1, 2)) for ab in s)
        hole, more, dn = g == 0, g > 1, g - 1.0
        out = [jnp.sum(g == k, (1, 2)) for k in range(T)]
        for s in (sh[0], sh[0] + sh[1], sh[0] + sh[1] + sh[2]):       # a doublon without a hole near it, and the reverse
            out += [jnp.sum(more & (around(hole, s) == 0), (1, 2)), jnp.sum(hole & (around(more, s) == 0), (1, 2))]
        out += [0.5 * jnp.sum(dn * around(dn, s), (1, 2)) for s in sh]
        return jnp.stack(out, 1).astype(jnp.float64)
    return f

def build(inst):
    L = int(round(inst["n_sites"] ** .5)); f = features_fn(L)
    return lambda p, n: jnp.where(jnp.any(n > TOP, 1), -jnp.inf, f(n) @ p["w"]) + 0j
