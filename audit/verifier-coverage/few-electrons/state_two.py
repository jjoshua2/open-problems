"""Two electrons in a singlet S state: sum_l,k s_k G_k(r1) G_k(r2) P_l(cos), G_k(r) = exp(-k r) times a quintic spline in sinh^-1(r / 0.3)."""
import jax.numpy as jnp

LMAX = 10


def build():
    def apply(p, x):
        r = x.reshape(-1, 2, 3)
        d = jnp.sqrt(jnp.sum(r * r, -1))
        u = d / 0.3
        t = jnp.minimum(jnp.log(u + jnp.sqrt(u * u + 1)), p["top"][0])
        h = p["h"][0]
        i = jnp.clip(jnp.floor(t / h).astype(int), 0, p["c"].shape[1] - 1)
        z, out = (t - i * h)[..., None], 0.0
        for a in p["c"]:
            out = out * z + a[i]
        c = jnp.sum(r[:, 0] * r[:, 1], -1) / (d[:, 0] * d[:, 1])
        P = [jnp.ones_like(c), c]
        for n in range(1, LMAX):
            P.append(((2 * n + 1) * c * P[n] - n * P[n - 1]) / (n + 1))
        P = jnp.stack(P, -1)[:, p["l"].astype(int)]
        psi = jnp.sum(p["s"] * out[:, 0] * out[:, 1] * P, -1)
        return jnp.log(psi.astype(jnp.complex128)) - p["k"][0] * (d[:, 0] + d[:, 1])
    return apply
