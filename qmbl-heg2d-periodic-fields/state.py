# HEG2D state: patunz 2D Slater-Jastrow-backflow (github.com/patunz/qmbl-heg2d @ 7ea9812f993ef36a26f9329a588ad6525f91a86e,
# Apache-2.0) + Grok angular/three-body layer + bounded C^inf periodic-field local correction from
# jjoshua2/open-problems branch heg-periodic-fields (research/heg-periodic-fields/return/evaluator.py, Apache-2.0).
# Prepared by an AI system (Grok Bot), not checked by a person.
from itertools import combinations, product
import numpy as np


def _angular(xp, params, delta, same, L):
    n = len(delta)
    rad2 = (delta ** 2).sum(-1)
    cutoff = xp.maximum(1.0 - 4.0 * rad2 / (L ** 2), 0.0) ** 3
    xy = delta[:, :, 0] + 1j * delta[:, :, 1]
    moments = {}
    fields = {}
    ans = 0.0
    harmonics = (1, 2, 3, 4, 6)

    def dot(a, b):
        return xp.real(a * xp.conj(b)).sum()

    for j, w in enumerate((1.2, 2.0, 3.0)):
        g = cutoff * xp.exp(-rad2 / (2.0 * w * w))
        for l in range(1, 7):
            z = g * (xy ** l)
            a, b = z * same, z * (~same)
            p, q = a.sum(1), b.sum(1)
            u, v, t = params["angular"][j, l]
            ans = ans + 0.5 * u * (dot(p, p) - dot(a, a)) + v * dot(p, q) + 0.5 * t * (dot(q, q) - dot(b, b))
            fields[j, l] = z / (3.0 * np.exp(-2.0 / (w ** 2)) * (2 ** l))
            moments[j, l] = fields[j, l].sum(1)

    if "ext" in params and np.asarray(params["ext"]).size > 0:
        norm = {key: val / xp.sqrt(1.0 + xp.real(val * xp.conj(val))) for key, val in moments.items()}
        terms = []
        for i, j in combinations(range(3), 2):
            for l in harmonics:
                terms.append(dot(moments[i, l], moments[j, l]) - dot(fields[i, l], fields[j, l]))
        for j in range(3):
            for a, b in ((1, 1), (1, 2), (2, 2), (2, 4), (3, 3)):
                terms.append(dot(norm[j, a] * norm[j, b], norm[j, a + b]))
        for j in range(3):
            for l in harmonics:
                f = norm[j, l] ** 2
                terms.append(dot(f, f))
        ans = ans - params["ext"] @ xp.stack(terms) / n
    return ans


def make(instance, xp):
    p = instance["params"]
    up, dn = int(p["N_up"]), int(p["N_dn"])
    n, r = up + dn, float(p["rs"])
    if (instance["model"], instance["lattice"], p.get("twist", "Gamma")) != ("HEG2D", "square", "Gamma"):
        raise ValueError("Expected HEG2D square Gamma")
    if up != (n if n % 2 else n // 2):
        raise ValueError("Unexpected spin sector")

    L = float(np.sqrt(np.pi * n))
    k = float(2.0 * np.pi / L)
    half = sorted([pt for pt in product(range(-7, 8), repeat=2) if pt > (0, 0)], key=lambda pt: pt[0] ** 2 + pt[1] ** 2)
    indices = np.asarray(half, dtype=np.float64)
    m = (indices ** 2).sum(1)
    if m[up // 2] == m[up // 2 - 1]:
        raise ValueError("Open shell")

    spin = np.arange(n) < up
    same = xp.asarray(spin[:, None] == spin[None, :])
    mask = xp.asarray(~np.eye(n, dtype=bool))
    shells = [xp.asarray(k * indices[m == l].T) for l in np.unique(m)[:8]]
    k_up = xp.asarray(k * indices[:up // 2].T) if up else None
    k_dn = xp.asarray(k * indices[:dn // 2].T) if dn else None
    eye2 = xp.asarray(np.eye(2))

    def single(params, x):
        b, c = params["base"], params["coeff"]
        pos = x.reshape(n, 2) / r
        dx = pos[:, None, :] - pos[None, :, :]
        d = dx - L * xp.round(dx / L)
        radius = xp.sqrt(xp.where(mask, (d * d).sum(2), 1.0)) * r
        rc = b[40]
        cut = (xp.minimum(radius - rc, 0.0) ** 3) * mask

        def poly(offset, gamma):
            a = b[offset:offset + 8]
            if gamma:
                a1 = (3.0 * a[0] * (rc ** 2) - gamma) / (rc ** 3)
                a = xp.concatenate([a[:1], xp.reshape(a1, (1,)), a[1:]])
            v = 0.0
            for z in a[::-1]:
                v = v * radius + z
            return cut * v

        eta = xp.where(same, poly(16, 0.0), poly(24, 0.0))
        moved = pos + (eta[:, :, None] * d).sum(1)
        J = 0.5 * xp.where(same, poly(0, 1.0 / 3.0), poly(8, 1.0)).sum()

        spectral = []
        for j, kmat in enumerate(shells):
            phase = pos @ kmat
            s_val = (xp.cos(phase).sum(0) ** 2 + xp.sin(phase).sum(0) ** 2 - n).sum()
            spectral.append(s_val)
            J = J + b[32 + j] * s_val

        sign = 1.0
        for group, kmat in ((moved[:up], k_up), (moved[up:], k_dn)):
            if len(group):
                ph = group @ kmat
                s_det, ld = xp.linalg.slogdet(xp.concatenate([xp.ones((len(group), 1)), xp.cos(ph), xp.sin(ph)], 1))
                sign = sign * s_det
                J = J + ld

        t = (1.0 - xp.cos(k * dx)).sum(-1) / (k ** 2)
        s = xp.sin(k * dx) / k
        terms = []
        for w in (0.48, 0.68, 0.95, 1.35):
            g = xp.exp(-t / (w ** 2)) * mask
            terms.extend([0.5 * (g * select).sum() for select in (same, ~same)])
            angulars = [s]
            if len(c) in (33, 41):
                a = s[:, :, :, None] * s[:, :, None, :] - (s ** 2).sum(-1)[:, :, None, None] * eye2 / 2.0
                angulars.append(a.reshape(n, n, 4))
            for v in angulars:
                p_ch, q_ch = [v * (g * select)[:, :, None] for select in (same, ~same)]
                terms.extend([
                    (p_ch.sum(1) ** 2).sum() - (p_ch ** 2).sum(),
                    (q_ch.sum(1) ** 2).sum() - (q_ch ** 2).sum(),
                    2.0 * (p_ch.sum(1) * q_ch.sum(1)).sum(),
                ])

        if len(c) == 41:
            terms.extend(spectral)
        if len(c) == 22:
            terms.append(_angular(xp, params, d, same, L))

        arg = c[:-1] @ xp.stack(terms) + c[-1]
        return sign, J + arg / ((1.0 + (arg / 1.5) ** 6) ** (1.0 / 6.0))

    return single


def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance, jnp), in_axes=(None, 0))


def numpy_batch(instance, params, x):
    single = make(instance, np)
    return np.asarray([single(params, row) for row in x]).T
