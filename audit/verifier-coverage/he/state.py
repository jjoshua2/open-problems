"""Helium: exp(-k s) times a polynomial in s = r1 + r2, t = r1 - r2, u = r12 (Hylleraas). x: (batch, 6), bohr."""
import jax.numpy as jnp

def build():
    def apply(params, x):
        c, k = params["c"], params["k"]
        r = x.reshape(-1, 2, 3)
        a = jnp.linalg.norm(r, axis=-1)
        u = jnp.linalg.norm(r[:, 0] - r[:, 1], axis=-1)
        s, t2 = a.sum(-1), (a[:, 0] - a[:, 1]) ** 2
        w, p, i = 5, 0.0, 0
        for l in range(w + 1):
            for m in range(w // 2 + 1):
                for n in range(w + 1):
                    if l + 2 * m + n <= w:
                        p, i = p + c[i] * s ** l * t2 ** m * u ** n, i + 1
        return -k * s + jnp.log(p.astype(jnp.complex128))
    return apply
