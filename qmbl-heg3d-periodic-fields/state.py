# HEG3D state: patunz 3D Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e,
# Apache-2.0) times exp(limiter(sixth-order periodic-field) + tanh(3D neutral-Gaussian spectrum)) from jjoshua2/open-problems
# branch heg-periodic-fields (research/heg-periodic-fields/return/evaluator3.py & state.py, Apache-2.0).
# Prepared by an AI system (Grok Bot), not checked by a person.
import itertools
import numpy as np
from scipy.special import erfc


def make(instance, xp):
    p = instance["params"]
    up, dn = int(p["N_up"]), int(p["N_dn"])
    n, r = up + dn, float(p["rs"])
    if instance["model"] != "HEG3D" or instance["lattice"] != "sc":
        raise ValueError("HEG3D simple cubic only")
    if p.get("twist", "Gamma") != "Gamma" or (up, dn) != (7, 7) or int(r) != r:
        raise ValueError("Unsupported population, twist, or radius")
    d = 3
    L = (n * 4 * np.pi / 3) ** (1 / 3)
    k = 2 * np.pi / L
    half = sorted((v for v in itertools.product(range(-6, 7), repeat=d)
                   if v > (0,) * d), key=lambda v: sum(t * t for t in v))
    modes = np.array(half)
    norm = (modes * modes).sum(1)
    shells = [xp.asarray(modes[norm == s] * k) for s in np.unique(norm)[:4]]
    spin = np.arange(n) < up
    same = xp.asarray(spin[:, None] == spin[None, :])
    mask = xp.asarray(~np.eye(n, dtype=bool))

    t0 = np.pi * 26 * 50 ** 2 / (2 * 5382.305237705831) * (r / 50) ** 1.5
    vectors = modes[norm * k * k <= 36] * k
    qvec = np.linalg.norm(vectors, axis=1)
    zvec = qvec ** 2 / 4
    weight = -(1 + r / 20) * t0 / r * 3 / n / qvec ** 2 * erfc(2 * np.sqrt(t0) * qvec / r)
    weight *= np.exp(-zvec) * zvec * (1 - 2 * zvec / 7)

    def single(params, x):
        b = xp.asarray(params["base"])
        pos = x.reshape(n, d) / r
        dx = pos[:, None, :] - pos[None, :, :]
        diff = dx - L * xp.round(dx / L)
        dist = r * xp.sqrt(xp.where(mask, (diff ** 2).sum(-1), 1.))
        cutoff = L * r / 2
        cut = xp.where(mask & (dist < cutoff), (dist - cutoff) ** 3, 0.)

        def radial(start, cusp):
            a = b[start:start + 8]
            if cusp:
                slope = (3 * cutoff ** 2 * a[0] - cusp) / cutoff ** 3
                a = xp.concatenate((a[:1], xp.reshape(slope, (1,)), a[1:]))
            val = 0.
            for qv in a[::-1]:
                val = val * dist + qv
            return cut * val

        u = xp.where(same, radial(0, 1 / (d + 1)), radial(8, 1 / (d - 1)))
        eta = xp.where(same, radial(16, 0), radial(24, 0))
        y = pos + (diff * eta[..., None]).sum(1)
        logamp, sign = u.sum() / 2, 1.
        for j, G in enumerate(shells):
            ph = pos @ G.T
            power = xp.cos(ph).sum(0) ** 2 + xp.sin(ph).sum(0) ** 2
            logamp += b[32 + j] * (power - n).sum()
        for group in (y[:up], y[up:]):
            if not len(group):
                continue
            phase = group @ xp.asarray(k * modes[:len(group) // 2].T)
            mat = xp.concatenate((xp.ones((len(group), 1)), xp.cos(phase), xp.sin(phase)), 1)
            s_det, logdet = xp.linalg.slogdet(mat)
            sign *= s_det
            logamp += logdet

        # 3D neutral-Gaussian reciprocal-space spectrum correction f_3(x) = x(1 - 2x/7), wrapped in tanh
        if "spectrum" in params:
            scale, center = params["spectrum"]
            ph = pos @ xp.asarray(vectors.T)
            power = xp.cos(ph).sum(0) ** 2 + xp.sin(ph).sum(0) ** 2
            logamp += xp.tanh(scale * (xp.asarray(weight) @ (power - n) - center))

        # Sixth-order C^inf torus-periodic distance & vector field + smooth sixth-order limiter
        c = xp.asarray(params["sixth"])
        q = pos * k
        dq = q[:, None, :] - q[None, :, :]
        v = 1.0 - xp.cos(dq)
        t = (v + v ** 2 / 6.0 + 2.0 * v ** 3 / 45.0).sum(2) / (k ** 2)
        s = xp.sin(dq) * (1.0 + v / 3.0 + 2.0 * v ** 2 / 15.0) / k
        feats = []
        for w in (0.48, 0.68, 0.95, 1.35):
            g = xp.exp(-t / (w ** 2)) * mask
            feats.extend([0.5 * (g * m).sum() for m in (same, ~same)])
            a_ch, h_ch = [(g * m)[:, :, None] * s for m in (same, ~same)]
            feats.extend([
                (a_ch.sum(1) ** 2).sum() - (a_ch ** 2).sum(),
                (h_ch.sum(1) ** 2).sum() - (h_ch ** 2).sum(),
                2.0 * (a_ch.sum(1) * h_ch.sum(1)).sum(),
            ])
        z = xp.stack(feats) @ c[:-1] + c[-1]
        logamp = logamp + z / (1.0 + (z / 1.5) ** 6) ** (1.0 / 6.0)
        return sign, logamp
    return single


def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance, jnp), in_axes=(None, 0))


def numpy_batch(instance, params, x):
    single = make(instance, np)
    return np.asarray([single(params, row) for row in x]).T
